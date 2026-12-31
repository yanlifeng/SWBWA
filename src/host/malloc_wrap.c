#include <stdlib.h>
#include <stdio.h>
#include <string.h>

#if SWBWA_ENABLE_HOST_MALLOC_WRAPPER
#  undef SWBWA_ENABLE_HOST_MALLOC_WRAPPER
#endif

#include "malloc_wrap.h"
#include "swbwa_mpi.h"

static size_t pool_stride;

/* Reserve once, outside the host payload tracker. CPEs account for the
 * individual live requests served out of this region, not its capacity. */
void *swbwa_host_pool_reserve(int fixed_insert)
{
    pool_stride = fixed_insert ? SWBWA_CPE_POOL_FIXED_BYTES : SWBWA_CPE_POOL_BYTES_PER_CPE;
    return malloc(pool_stride * SWBWA_CPE_COUNT);
}

size_t swbwa_host_pool_stride(void)
{
    return pool_stride;
}

#if SWBWA_ENABLE_HOST_MALLOC_STATS
#include <stdint.h>
#include <limits.h>
#include <pthread.h>
#include <time.h>
#include "khash.h"

/* A side table preserves libc pointers across pipeline threads and can
 * distinguish pointers returned by an uninstrumented library. */
KHASH_MAP_INIT_INT64(allocations, size_t)
static pthread_mutex_t stats_mutex = PTHREAD_MUTEX_INITIALIZER;
static khash_t(allocations) *allocations;
static struct {
    size_t live, peak, unmatched, errors, cpe_upper, pool_used, joint_peak;
    int trace;
    size_t last, count, dropped;
    struct { unsigned long long ns; size_t bytes; } events[16384];
} heap;

/* Same-node rank traces use the node's monotonic clock. Suppress changes
 * below 64 KiB since the last event; the local peak is still exact. */
static void heap_changed(void)
{
    struct timespec now;
    if (heap.live > heap.peak) heap.peak = heap.live;
    if (!heap.trace || (heap.live > heap.last ? heap.live - heap.last :
                         heap.last - heap.live) < 65536) return;
    if (heap.count == sizeof(heap.events) / sizeof(heap.events[0]) ||
        clock_gettime(CLOCK_MONOTONIC, &now)) {
        ++heap.dropped;
        return;
    }
    heap.last = heap.live;
    heap.events[heap.count].ns = (unsigned long long)now.tv_sec * 1000000000 + now.tv_nsec;
    heap.events[heap.count++].bytes = heap.live;
}

static void forget_address(uintptr_t address)
{
    khiter_t slot;
    if (!address || !allocations) return;
    slot = kh_get(allocations, allocations, address);
    if (slot == kh_end(allocations)) {
        ++heap.unmatched;
        return;
    }
    heap.live -= kh_val(allocations, slot);
    kh_del(allocations, allocations, slot);
}

static void remember_address(void *ptr, size_t bytes)
{
    khiter_t slot;
    int inserted;
    if (!ptr || !allocations) return;
    slot = kh_put(allocations, allocations, (uintptr_t)ptr, &inserted);
    if (inserted < 0) { ++heap.errors; return; }
    if (!inserted) {
        ++heap.errors;
        heap.live -= kh_val(allocations, slot);
    }
    kh_val(allocations, slot) = bytes;
    heap.live += bytes;
}

void swbwa_host_malloc_stats_cpe(const size_t *live, const size_t *peak,
                                 const long *pool_used, size_t count)
{
    size_t i, current = 0, upper = 0, used = 0;
    for (i = 0; i < count; ++i) {
        current += live[i];
        upper += peak[i];
        if (pool_used) used += pool_used[i];
    }
    pthread_mutex_lock(&stats_mutex);
    if (heap.live + current > heap.joint_peak) heap.joint_peak = heap.live + current;
    if (upper > heap.cpe_upper) heap.cpe_upper = upper;
    if (used > heap.pool_used) heap.pool_used = used;
    pthread_mutex_unlock(&stats_mutex);
}

typedef struct {
    unsigned long long malloc_calls;
    unsigned long long calloc_calls;
    unsigned long long realloc_calls;
    unsigned long long strdup_calls;
    unsigned long long free_calls;
    unsigned long long failed_calls;
    unsigned long long malloc_bytes;
    unsigned long long calloc_bytes;
    unsigned long long realloc_bytes;
    unsigned long long strdup_bytes;
    size_t largest_request;
    const char *largest_file;
    const char *largest_func;
    unsigned int largest_line;
} host_malloc_stats_t;

typedef struct {
    unsigned long long vm_peak_kib;
    unsigned long long vm_size_kib;
    unsigned long long vm_hwm_kib;
    unsigned long long vm_rss_kib;
    int available;
} process_memory_stats_t;

static host_malloc_stats_t host_malloc_stats;

static void update_largest_request(size_t bytes, const char *file,
                                   unsigned int line, const char *func)
{
    if (bytes <= host_malloc_stats.largest_request) return;

    host_malloc_stats.largest_request = bytes;
    host_malloc_stats.largest_file = file;
    host_malloc_stats.largest_line = line;
    host_malloc_stats.largest_func = func;
}

static void record_request(unsigned long long *calls,
                           unsigned long long *requested_bytes,
                           size_t bytes, const char *file,
                           unsigned int line, const char *func)
{
    ++*calls;
    *requested_bytes += (unsigned long long)bytes;
    update_largest_request(bytes, file, line, func);
}

static void record_failure(size_t bytes)
{
    if (bytes > 0) ++host_malloc_stats.failed_calls;
}

static void read_process_memory_stats(process_memory_stats_t *stats)
{
    char line[256];
    FILE *status;

    memset(stats, 0, sizeof(*stats));
    status = fopen("/proc/self/status", "r");
    if (status == NULL) return;

    while (fgets(line, sizeof(line), status) != NULL) {
        if (sscanf(line, "VmPeak: %llu kB", &stats->vm_peak_kib) == 1)
            continue;
        if (sscanf(line, "VmSize: %llu kB", &stats->vm_size_kib) == 1)
            continue;
        if (sscanf(line, "VmHWM: %llu kB", &stats->vm_hwm_kib) == 1)
            continue;
        if (sscanf(line, "VmRSS: %llu kB", &stats->vm_rss_kib) == 1)
            continue;
    }
    fclose(status);
    stats->available = stats->vm_hwm_kib || stats->vm_rss_kib;
}

static void print_bytes(const char *label, unsigned long long bytes)
{
    const double mib = (double)bytes / (1024.0 * 1024.0);
    const double gib = mib / 1024.0;

    fprintf(stderr, "    %-42s %10.3f GiB  (%12.3f MiB)\n",
            label, gib, mib);
}

void swbwa_host_malloc_stats_init(void)
{
    const char *trace = getenv("SWBWA_HEAP_TRACE");
    memset(&heap, 0, sizeof(heap));
    heap.trace = trace && strcmp(trace, "1") == 0;
    allocations = kh_init(allocations);
    if (!allocations) ++heap.errors;
    memset(&host_malloc_stats, 0, sizeof(host_malloc_stats));
}

static void swbwa_host_malloc_stats_print_body(void)
{
    process_memory_stats_t memory;
    unsigned long long total_calls;
    unsigned long long total_bytes;
    FILE *trace = stderr;
#if SWBWA_USE_MPI
    const char *prefix = getenv("SWBWA_RANK_REPORT_PREFIX");
    if (heap.trace && prefix && *prefix) {
        /* Ordered MPI printing does not serialize launcher pipe draining. */
        char path[PATH_MAX];
        int n = snprintf(path, sizeof(path), "%s.heap%06d.log", prefix, swbwa_mpi_rank());
        if (n < 0 || (size_t)n >= sizeof(path) || !(trace = fopen(path, "wx"))) {
            trace = stderr;
            ++heap.errors;
        }
    }
#endif

    read_process_memory_stats(&memory);
    fprintf(trace, "[SWBWA heap] rank=%d host_peak=%zu host_live=%zu"
            " joint_observed=%zu cpe_upper=%zu pool_backing=%llu pool_used=%zu"
            " unmatched=%zu errors=%zu hwm_kib=%llu events=%zu dropped=%zu"
            " metric=live_requests\n",
            swbwa_mpi_rank(), heap.peak, heap.live, heap.joint_peak, heap.cpe_upper,
            (unsigned long long)pool_stride * SWBWA_CPE_COUNT,
            heap.pool_used, heap.unmatched, heap.errors, memory.vm_hwm_kib,
            heap.count, heap.dropped);
    for (size_t i = 0; i < heap.count; ++i)
        fprintf(trace, "[SWBWA heap event] %d %llu %zu\n",
                swbwa_mpi_rank(), heap.events[i].ns, heap.events[i].bytes);
    if (trace != stderr && fclose(trace) != 0)
        fprintf(stderr, "[E::heap] rank %d could not flush heap trace\n", swbwa_mpi_rank());
    total_calls = host_malloc_stats.malloc_calls +
                  host_malloc_stats.calloc_calls +
                  host_malloc_stats.realloc_calls +
                  host_malloc_stats.strdup_calls;
    total_bytes = host_malloc_stats.malloc_bytes +
                  host_malloc_stats.calloc_bytes +
                  host_malloc_stats.realloc_bytes +
                  host_malloc_stats.strdup_bytes;

    fprintf(stderr,
            "\n"
            "===================== Host Memory Report =====================\n");
#if SWBWA_USE_MPI
    fprintf(stderr, "  MPI rank: %06d / %06d\n",
            swbwa_mpi_rank(), swbwa_mpi_size());
#endif
    fprintf(stderr, "  Process memory (/proc/self/status, per rank)\n");
    if (memory.available) {
        print_bytes("peak virtual memory (VmPeak)", memory.vm_peak_kib << 10);
        print_bytes("current virtual memory (VmSize)", memory.vm_size_kib << 10);
        if (memory.vm_hwm_kib)
            print_bytes("peak resident memory (VmHWM)", memory.vm_hwm_kib << 10);
        if (memory.vm_rss_kib)
            print_bytes("current resident memory (VmRSS)", memory.vm_rss_kib << 10);
    } else {
        fprintf(stderr, "    resident memory statistics unavailable\n");
    }

    fprintf(stderr, "\n  Wrapped allocation requests (tracked heap demand, not RSS)\n");
    fprintf(stderr, "    %-42s %10llu\n", "malloc calls", host_malloc_stats.malloc_calls);
    fprintf(stderr, "    %-42s %10llu\n", "calloc calls", host_malloc_stats.calloc_calls);
    fprintf(stderr, "    %-42s %10llu\n", "realloc calls", host_malloc_stats.realloc_calls);
    fprintf(stderr, "    %-42s %10llu\n", "strdup calls", host_malloc_stats.strdup_calls);
    fprintf(stderr, "    %-42s %10llu\n", "free calls", host_malloc_stats.free_calls);
    fprintf(stderr, "    %-42s %10llu\n", "allocation calls", total_calls);
    fprintf(stderr, "    %-42s %10llu\n", "failed allocation calls", host_malloc_stats.failed_calls);

    fprintf(stderr, "\n  Requested bytes (cumulative, not concurrent)\n");
    print_bytes("malloc", host_malloc_stats.malloc_bytes);
    print_bytes("calloc", host_malloc_stats.calloc_bytes);
    print_bytes("realloc target sizes", host_malloc_stats.realloc_bytes);
    print_bytes("strdup", host_malloc_stats.strdup_bytes);
    print_bytes("total requested", total_bytes);
    print_bytes("largest single request", host_malloc_stats.largest_request);
    if (host_malloc_stats.largest_file != NULL) {
        fprintf(stderr, "    largest request site: %s:%u (%s)\n",
                host_malloc_stats.largest_file,
                host_malloc_stats.largest_line,
                host_malloc_stats.largest_func);
    }
    fprintf(stderr,
            "==============================================================\n"
            "\n");
}

void swbwa_host_malloc_stats_print(void)
{
    swbwa_mpi_print_rank_ordered(swbwa_host_malloc_stats_print_body);
    kh_destroy(allocations, allocations);
    allocations = NULL;
}
#else
void swbwa_host_malloc_stats_init(void)
{
}

void swbwa_host_malloc_stats_print(void)
{
}
#endif

void *wrap_malloc(size_t size, const char *file, unsigned int line, const char *func)
{
    return wrap_aligned_malloc(size, 0, file, line, func);
}

void *wrap_aligned_malloc(size_t size, size_t alignment, const char *file,
                          unsigned int line, const char *func)
{
    void *ptr;

#if SWBWA_ENABLE_HOST_MALLOC_STATS
    pthread_mutex_lock(&stats_mutex);
    record_request(&host_malloc_stats.malloc_calls,
                   &host_malloc_stats.malloc_bytes,
                   size, file, line, func);
#else
    (void)file;
    (void)line;
    (void)func;
#endif
    if (!alignment || posix_memalign(&ptr, alignment, size) != 0)
        ptr = malloc(size);
#if SWBWA_ENABLE_HOST_MALLOC_STATS
    if (ptr == NULL) record_failure(size);
    remember_address(ptr, size);
    heap_changed();
    pthread_mutex_unlock(&stats_mutex);
#endif
    return ptr;
}

void wrap_free(void *ptr, const char *file, unsigned int line, const char *func)
{
    (void)file;
    (void)line;
    (void)func;
#if SWBWA_ENABLE_HOST_MALLOC_STATS
    pthread_mutex_lock(&stats_mutex);
    ++host_malloc_stats.free_calls;
    forget_address((uintptr_t)ptr);
    heap_changed();
    pthread_mutex_unlock(&stats_mutex);
#endif
    free(ptr);
}

void *wrap_realloc(void *ptr, size_t size, const char *file, unsigned int line, const char *func)
{
    void *new_ptr;

#if SWBWA_ENABLE_HOST_MALLOC_STATS
    uintptr_t old = (uintptr_t)ptr;
    pthread_mutex_lock(&stats_mutex);
    record_request(&host_malloc_stats.realloc_calls,
                   &host_malloc_stats.realloc_bytes,
                   size, file, line, func);
#else
    (void)file;
    (void)line;
    (void)func;
#endif
    new_ptr = realloc(ptr, size);
#if SWBWA_ENABLE_HOST_MALLOC_STATS
    if (new_ptr == NULL && size > 0) record_failure(size);
    else {
        forget_address(old);
        remember_address(new_ptr, size);
        heap_changed();
    }
    pthread_mutex_unlock(&stats_mutex);
#endif
    return new_ptr;
}

void *wrap_calloc(size_t nmemb, size_t size, const char *file, unsigned int line, const char *func)
{
    size_t bytes;
    void *ptr;

    if (size != 0 && nmemb > (size_t)-1 / size) {
#if SWBWA_ENABLE_HOST_MALLOC_STATS
        pthread_mutex_lock(&stats_mutex);
        ++host_malloc_stats.calloc_calls;
        ++host_malloc_stats.failed_calls;
        pthread_mutex_unlock(&stats_mutex);
#else
        (void)file;
        (void)line;
        (void)func;
#endif
        return NULL;
    }

    bytes = nmemb * size;
#if SWBWA_ENABLE_HOST_MALLOC_STATS
    pthread_mutex_lock(&stats_mutex);
    record_request(&host_malloc_stats.calloc_calls,
                   &host_malloc_stats.calloc_bytes,
                   bytes, file, line, func);
    pthread_mutex_unlock(&stats_mutex);
#else
    (void)file;
    (void)line;
    (void)func;
#endif
    ptr = malloc(bytes);
#if SWBWA_ENABLE_HOST_MALLOC_STATS
    pthread_mutex_lock(&stats_mutex);
    if (!ptr) record_failure(bytes);
    remember_address(ptr, bytes);
    heap_changed();
    pthread_mutex_unlock(&stats_mutex);
#endif
    if (ptr != NULL) {
        memset(ptr, 0, bytes);
    }
    return ptr;
}

char *wrap_strdup(const char *s, const char *file, unsigned int line, const char *func)
{
    size_t len;
    char *copy;

    if (s == NULL) {
#if SWBWA_ENABLE_HOST_MALLOC_STATS
        pthread_mutex_lock(&stats_mutex);
        ++host_malloc_stats.strdup_calls;
        ++host_malloc_stats.failed_calls;
        pthread_mutex_unlock(&stats_mutex);
#else
        (void)file;
        (void)line;
        (void)func;
#endif
        return NULL;
    }

    len = strlen(s) + 1;
#if SWBWA_ENABLE_HOST_MALLOC_STATS
    pthread_mutex_lock(&stats_mutex);
    record_request(&host_malloc_stats.strdup_calls,
                   &host_malloc_stats.strdup_bytes,
                   len, file, line, func);
#else
    (void)file;
    (void)line;
    (void)func;
#endif
    copy = malloc(len);
    if (copy != NULL) {
        memcpy(copy, s, len);
    }
#if SWBWA_ENABLE_HOST_MALLOC_STATS
    if (!copy) record_failure(len);
    remember_address(copy, len);
    heap_changed();
    pthread_mutex_unlock(&stats_mutex);
#endif
    return copy;
}
