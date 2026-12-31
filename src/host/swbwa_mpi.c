#include "swbwa_config.h"
#include "swbwa_mpi.h"
#include "swbwa_io.h"
#if SWBWA_OUTPUT_MODE == SWBWA_OUTPUT_SINGLE_ORDERED
#include "swbwa_output.h"
#endif

#include <errno.h>
#include <inttypes.h>
#include <limits.h>
#include <pthread.h>
#include <sched.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>

#include "malloc_wrap.h"

#if SWBWA_USE_MPI
#include <mpi.h>
#endif

static int mpi_rank;
static int mpi_size = 1;
static int mpi_initialized;

#if SWBWA_USE_MPI
enum progress_phase { PROGRESS_READING, PROGRESS_DRAINING, PROGRESS_CLEANUP };
/* Four maximum writer backoffs (32 ms each). */
static const double prefix_hint_seconds = 0.128;

typedef struct {
    pthread_t thread;
    pthread_mutex_t mutex;
    uint64_t progress_calls;
    uint64_t calls_over_1ms;
    uint64_t calls_over_10ms;
    uint64_t calls_over_100ms;
    uint64_t calls_over_1s;
    double progress_seconds;
    double progress_max_seconds;
    double lifetime_seconds;
    int probe_batch;
    enum progress_phase phase;
    double reader_done_at;
    double pipeline_done_at;
    double cleanup_seconds;
    uint64_t drain_calls;
    uint64_t cleanup_calls;
    uint64_t drain_pauses;
    uint64_t drain_yields;
    double pressure_until;
    uint64_t pressure_yields;
    uint64_t sustained_yields;
    uint64_t pressure_cap;
    uint64_t pressure_probes;
    uint64_t pressure_calls;
    uint64_t peak_extra;
    uint64_t pressure_episodes;
    double pressure_seconds;
    double pause_seconds;
    int debug_enabled;
    int stop_requested;
    int failed;
    int started;
} swbwa_mpi_progress_thread_t;

static swbwa_mpi_progress_thread_t progress_thread = {
    .mutex = PTHREAD_MUTEX_INITIALIZER
};

static double mpi_progress_now(void)
{
    struct timespec now;

    if (clock_gettime(CLOCK_MONOTONIC, &now) != 0) return 0.0;
    return (double)now.tv_sec + (double)now.tv_nsec * 1.0e-9;
}

static void mpi_progress_pause(void)
{
    struct timespec deadline;

    if (clock_gettime(CLOCK_MONOTONIC, &deadline) != 0) return;
    deadline.tv_nsec += 1000000;
    if (deadline.tv_nsec >= 1000000000) {
        ++deadline.tv_sec;
        deadline.tv_nsec -= 1000000000;
    }
    while (clock_nanosleep(CLOCK_MONOTONIC, TIMER_ABSTIME,
                           &deadline, NULL) == EINTR) {
    }
}

static int mpi_progress_stop_requested(enum progress_phase *phase, double *pressure_until)
{
    int stop_requested;

    pthread_mutex_lock(&progress_thread.mutex);
    stop_requested = progress_thread.stop_requested;
    *phase = progress_thread.phase;
    *pressure_until = progress_thread.pressure_until;
    pthread_mutex_unlock(&progress_thread.mutex);
    return stop_requested;
}

#if SWBWA_OUTPUT_MODE == SWBWA_OUTPUT_SINGLE_ORDERED
static int ordered_pressure_cap(int batch, uint64_t *cap)
{
    const char *value = getenv("SWBWA_ORDERED_EXTRA_PROBES");
    const uint64_t sweep = 2ULL * mpi_size;
    uint64_t budget = batch > 1 && sweep > (uint64_t)batch ? sweep - batch : 0;

    if (value && strcmp(value, "auto")) {
        char *end;
        errno = 0;
        unsigned long long limit = strtoull(value, &end, 10);
        if (errno || *value < '0' || *value > '9' || *end || limit > UINT32_MAX) {
            if (!mpi_rank)
                fprintf(stderr, "[E::MPI progress] SWBWA_ORDERED_EXTRA_PROBES must be auto or 0..4294967295\n");
            errno = EINVAL;
            return -1;
        }
        if (limit < budget) budget = limit;
        if (!mpi_rank)
            fprintf(stderr, "[MPI progress] ranks=%d batch=%d extra_limit=%llu effective_extra=%" PRIu64 "\n",
                    mpi_size, batch, limit, budget);
    }
    *cap = budget;
    return 0;
}
#endif

static void *mpi_progress_thread_main(void *unused)
{
    double lifetime_start = mpi_progress_now();
    double pressure_until, pressure_start = 0;
    const int batch = progress_thread.probe_batch;
    const int large_cursor = batch > 1 && mpi_size > batch;
    /* Only a timed pause replenishes the transient boost budget. */
    const uint64_t extra_budget = progress_thread.pressure_cap;
    uint64_t credit = extra_budget;
    int remaining = batch, extra_batch = 0;
    enum progress_phase phase;

    (void)unused;
    while (!mpi_progress_stop_requested(&phase, &pressure_until)) {
        double start = mpi_progress_now();
        double seconds;

        if (swbwa_mpi_progress() != 0) {
            pthread_mutex_lock(&progress_thread.mutex);
            progress_thread.failed = 1;
            pthread_mutex_unlock(&progress_thread.mutex);
            break;
        }
        seconds = mpi_progress_now() - start;
        if (progress_thread.debug_enabled) {
            ++progress_thread.progress_calls;
            progress_thread.pressure_calls += extra_batch;
            progress_thread.drain_calls += phase == PROGRESS_DRAINING;
            progress_thread.cleanup_calls += phase == PROGRESS_CLEANUP;
            progress_thread.progress_seconds += seconds;
            if (seconds > progress_thread.progress_max_seconds)
                progress_thread.progress_max_seconds = seconds;
            if (seconds >= 0.001) ++progress_thread.calls_over_1ms;
            if (seconds >= 0.010) ++progress_thread.calls_over_10ms;
            if (seconds >= 0.100) ++progress_thread.calls_over_100ms;
            if (seconds >= 1.000) ++progress_thread.calls_over_1s;
        }
        if (--remaining == 0) {
            int drain_prefix = phase != PROGRESS_READING && large_cursor;
            int boost = phase == PROGRESS_READING && start < pressure_until;
            remaining = batch;
            extra_batch = 0;
            if (boost && !pressure_start) {
                pressure_start = start;
                ++progress_thread.pressure_episodes;
            } else if (!boost && pressure_start) {
                progress_thread.pressure_seconds += start - pressure_start;
                pressure_start = 0;
            }
            if (drain_prefix) {
                /* Reader collectives no longer service the ordered cursor.
                 * Local pipeline completion does not imply all peers have
                 * published their chunks. Yield, but keep polling for them. */
                ++progress_thread.drain_yields;
                sched_yield();
            } else if (large_cursor && extra_budget && boost &&
                       start - pressure_start >= prefix_hint_seconds) {
                /* A single hint expires before this point. Repeated misses
                 * can stall the Writer, then the Processor and finally the
                 * Reader itself. Do not wait for EOF to break that cycle. */
                ++progress_thread.sustained_yields;
                sched_yield();
            } else if (boost && credit) {
                if (credit < (uint64_t)batch) remaining = (int)credit;
                credit -= remaining;
                extra_batch = 1;
                if (extra_budget - credit > progress_thread.peak_extra)
                    progress_thread.peak_extra = extra_budget - credit;
                ++progress_thread.pressure_yields;
                progress_thread.pressure_probes += remaining;
                sched_yield();
            } else {
                double before = progress_thread.debug_enabled ? mpi_progress_now() : 0;
                credit = extra_budget;
                progress_thread.drain_pauses += phase == PROGRESS_DRAINING;
                mpi_progress_pause();
                if (progress_thread.debug_enabled)
                    progress_thread.pause_seconds += mpi_progress_now() - before;
            }
        }
    }
    const double stopped_at = mpi_progress_now();
    if (pressure_start) progress_thread.pressure_seconds += stopped_at - pressure_start;
    progress_thread.lifetime_seconds = stopped_at - lifetime_start;
    pthread_mutex_lock(&progress_thread.mutex);
    if (progress_thread.pipeline_done_at && stopped_at > progress_thread.pipeline_done_at)
        progress_thread.cleanup_seconds = stopped_at - progress_thread.pipeline_done_at;
    pthread_mutex_unlock(&progress_thread.mutex);
    return NULL;
}

static void mpi_progress_thread_report_body(void)
{
    double average_us = progress_thread.progress_calls > 0
                      ? progress_thread.progress_seconds * 1.0e6 /
                        (double)progress_thread.progress_calls
                      : 0.0;

    fprintf(stderr,
            "\n"
            "================ MPI Progress Thread Debug =================\n"
            "  MPI rank: %06d / %06d\n"
            "  lifetime                                      %10.6f s\n"
            "  MPI_Iprobe batch                              %10d\n"
            "  ordered drain yields                          %10" PRIu64 "\n"
            "  ordered drain calls                           %10" PRIu64 "\n"
            "  ordered drain pauses                          %10" PRIu64 "\n"
            "  ordered drain wall                            %10.6f s\n"
            "  ordered cleanup calls                         %10" PRIu64 "\n"
            "  ordered cleanup wall                          %10.6f s\n"
            "  ordered pressure episodes                     %10" PRIu64 "\n"
            "  ordered pressure yields                       %10" PRIu64 "\n"
            "  ordered pressure sustained yields             %10" PRIu64 "\n"
            "  ordered extra probe cap                       %10" PRIu64 "\n"
            "  ordered extra probe peak                      %10" PRIu64 "\n"
            "  ordered extra probe budget                    %10" PRIu64 "\n"
            "  ordered extra probe calls                     %10" PRIu64 "\n"
            "  ordered pressure window                       %10.6f s\n"
            "  MPI progress timed pauses                     %10.6f s\n"
            "  MPI_Iprobe calls                              %10" PRIu64 "\n"
            "  MPI_Iprobe total                              %10.6f s\n"
            "  MPI_Iprobe average                            %10.3f us\n"
            "  MPI_Iprobe maximum                            %10.6f s\n"
            "  calls >= 1 ms                                 %10" PRIu64 "\n"
            "  calls >= 10 ms                                %10" PRIu64 "\n"
            "  calls >= 100 ms                               %10" PRIu64 "\n"
            "  calls >= 1 s                                  %10" PRIu64 "\n"
            "============================================================\n"
            "\n",
            mpi_rank, mpi_size,
            progress_thread.lifetime_seconds,
            progress_thread.probe_batch,
            progress_thread.drain_yields,
            progress_thread.drain_calls,
            progress_thread.drain_pauses,
            progress_thread.reader_done_at && progress_thread.pipeline_done_at ?
                progress_thread.pipeline_done_at - progress_thread.reader_done_at : 0.0,
            progress_thread.cleanup_calls,
            progress_thread.cleanup_seconds,
            progress_thread.pressure_episodes,
            progress_thread.pressure_yields,
            progress_thread.sustained_yields,
            progress_thread.pressure_cap,
            progress_thread.peak_extra,
            progress_thread.pressure_probes,
            progress_thread.pressure_calls,
            progress_thread.pressure_seconds,
            progress_thread.pause_seconds,
            progress_thread.progress_calls,
            progress_thread.progress_seconds,
            average_us,
            progress_thread.progress_max_seconds,
            progress_thread.calls_over_1ms,
            progress_thread.calls_over_10ms,
            progress_thread.calls_over_100ms,
            progress_thread.calls_over_1s);
}
#endif

#if SWBWA_USE_MPI && \
    SWBWA_MPI_INPUT_MODE == SWBWA_MPI_INPUT_DYNAMIC
typedef struct {
    int64_t start;
    int64_t end;
    int64_t records;
    double stage2_seconds;
    int claimed;
    int completed;
} swbwa_chunk_debug_t;

typedef struct {
    FILE *boundary_file;
    const char *read1_path;
    int64_t *chunk_boundaries;
    int64_t *record_offsets;
    int64_t *claimed_chunk_ids;
    swbwa_chunk_debug_t *chunk_debug;
    int64_t body_chunk_count;
    int64_t split_head;  /* number of nominal chunks split at startup */
    int64_t medium_chunk_count;
    int64_t chunk_count;
    int64_t chunk_bytes;
    int64_t micro_chunk_bytes;
    int64_t fine_chunk_bytes;
    int64_t tail_start;
    int64_t tail_bytes;
    int64_t fine_start;
    int64_t fine_bytes;
    int64_t file_size;
    int64_t local_chunks;
    int64_t local_records;
    int64_t local_bytes;
    int64_t next_calls;
    int64_t rma_attempts;
    int64_t remote_attempts;
    int64_t out_of_range_tickets;
    int64_t empty_chunks;
    int64_t remote_chunks;
    double setup_win_create_seconds;
    double setup_barrier_seconds;
    double next_seconds;
    double rma_seconds;
    double win_lock_seconds;
    double fetch_and_op_seconds;
    double win_unlock_seconds;
    double boundary_seconds;
    double close_barrier_seconds;
    double close_win_free_seconds;
    int debug_enabled;
    int opened;
    int next_queue;
    int global_tickets;
    int online_index;
    int64_t *prefix;
    MPI_Win prefix_window;
    int exhausted;
    int tail_percent;
    int fine_tail_waves;
    unsigned long long local_ticket;
    MPI_Win ticket_window;
} swbwa_fastq_scheduler_t;
#endif

typedef struct {
    char *header;
    char *sequence;
    char *plus;
    char *quality;
    size_t header_capacity;
    size_t sequence_capacity;
    size_t plus_capacity;
    size_t quality_capacity;
} swbwa_fastq_record_buffer_t;

#if SWBWA_USE_MPI && \
    SWBWA_MPI_INPUT_MODE == SWBWA_MPI_INPUT_DYNAMIC
#include "swbwa_tail.h"
static swbwa_fastq_scheduler_t chunk_scheduler;

/* The tail defaults stay overridable at compile time so builds can disable
 * tail refinement without depending on the runtime environment. */
#ifndef SWBWA_MPI_DEFAULT_FINE_TAIL_WAVES
#define SWBWA_MPI_DEFAULT_FINE_TAIL_WAVES 2
#endif
#if SWBWA_MPI_DEFAULT_FINE_TAIL_WAVES < 0
#error "SWBWA_MPI_DEFAULT_FINE_TAIL_WAVES must be non-negative"
#endif
enum {
    SWBWA_MPI_MICRO_CHUNK_DIVISOR = 4,
    SWBWA_MPI_FINE_CHUNK_DIVISOR = 4
};

static double scheduler_debug_now(void)
{
    struct timespec now;

    if (!chunk_scheduler.debug_enabled) return 0.0;
    if (clock_gettime(CLOCK_MONOTONIC, &now) != 0) return 0.0;
    return (double)now.tv_sec + (double)now.tv_nsec * 1.0e-9;
}

static void scheduler_debug_finish_next(double start)
{
    if (chunk_scheduler.debug_enabled)
        chunk_scheduler.next_seconds += scheduler_debug_now() - start;
}
#endif

static int64_t fastq_file_size(const char *path)
{
    struct stat st;

    if (swbwa_io_stat(path, &st) != 0) {
        fprintf(stderr, "[E::FASTQ input] cannot stat '%s': %s\n",
                path, strerror(errno));
        return -1;
    }
    if (!S_ISREG(st.st_mode)) {
        fprintf(stderr, "[E::FASTQ input] '%s' is not a regular file\n", path);
        return -1;
    }
    if (st.st_size < 0 || (uintmax_t)st.st_size > INT64_MAX) {
        fprintf(stderr, "[E::FASTQ input] invalid file size for '%s'\n", path);
        return -1;
    }
    return (int64_t)st.st_size;
}

static size_t fastq_line_length(const char *line, size_t length)
{
    while (length > 0 && (line[length - 1] == '\n' || line[length - 1] == '\r'))
        --length;
    return length;
}

static int fastq_record_is_valid(const char *header, ssize_t header_len,
                                 const char *sequence, ssize_t sequence_len,
                                 const char *plus, ssize_t plus_len,
                                 const char *quality, ssize_t quality_len)
{
    return header_len > 0 && header[0] == '@' &&
           sequence_len >= 0 && plus_len > 0 && plus[0] == '+' &&
           quality_len >= 0 &&
           fastq_line_length(sequence, (size_t)sequence_len) ==
           fastq_line_length(quality, (size_t)quality_len);
}

static void fastq_record_buffer_destroy(swbwa_fastq_record_buffer_t *buffer)
{
    /* getline owns these allocations. Pair them with libc free, not
     * the application's allocation-tracking macro. */
    (free)(buffer->header);
    (free)(buffer->sequence);
    (free)(buffer->plus);
    (free)(buffer->quality);
    memset(buffer, 0, sizeof(*buffer));
}

static int read_fastq_record(FILE *file, const char *path,
                             swbwa_fastq_record_buffer_t *buffer,
                             int64_t *start, int64_t *end,
                             int64_t *sequence_bases)
{
    off_t position;
    ssize_t header_len, sequence_len, plus_len, quality_len;

    position = ftello(file);
    if (position < 0) return -1;
    header_len = getline(&buffer->header, &buffer->header_capacity, file);
    if (header_len < 0) {
        if (feof(file)) return 0;
        fprintf(stderr, "[E::FASTQ input] cannot read '%s': %s\n",
                path, strerror(errno));
        return -1;
    }

    sequence_len = getline(&buffer->sequence, &buffer->sequence_capacity, file);
    plus_len = getline(&buffer->plus, &buffer->plus_capacity, file);
    quality_len = getline(&buffer->quality, &buffer->quality_capacity, file);
    if (!fastq_record_is_valid(buffer->header, header_len,
                               buffer->sequence, sequence_len,
                               buffer->plus, plus_len,
                               buffer->quality, quality_len)) {
        fprintf(stderr,
                "[E::FASTQ input] invalid FASTQ record in '%s' at byte %"
                PRId64 "\n",
                path, (int64_t)position);
        return -1;
    }

    *start = (int64_t)position;
    position = ftello(file);
    if (position < 0) return -1;
    *end = (int64_t)position;
    *sequence_bases = (int64_t)fastq_line_length(
        buffer->sequence, (size_t)sequence_len);
    return 1;
}

int swbwa_fastq_chunk_bytes(const char *read1_path,
                            const char *read2_path,
                            int64_t bytes_per_cg,
                            int64_t *file_size_out,
                            int64_t *chunk_bytes_out)
{
    int64_t file_size;
    int64_t chunk_bytes;

    if (bytes_per_cg <= 0 || file_size_out == NULL ||
        chunk_bytes_out == NULL) {
        errno = EINVAL;
        return -1;
    }
    file_size = fastq_file_size(read1_path);
    if (file_size < 0) return -1;
    if (read2_path != NULL) {
        int64_t mate_size = fastq_file_size(read2_path);

        if (mate_size < 0) return -1;
        if (mate_size != file_size) {
            fprintf(stderr,
                    "[E::FASTQ input] paired FASTQ sizes differ: %" PRId64
                    " != %" PRId64 "\n", file_size, mate_size);
            return -1;
        }
    }
    if (bytes_per_cg > INT64_MAX / SWBWA_CG_COUNT) {
        errno = EOVERFLOW;
        return -1;
    }

    chunk_bytes = bytes_per_cg * SWBWA_CG_COUNT;
    if (file_size == 0) chunk_bytes = 1;
    else if (chunk_bytes > file_size) chunk_bytes = file_size;
    if (chunk_bytes > SWBWA_CPE_FORMAT_BUFFER_BYTES) {
        fprintf(stderr,
                "[E::FASTQ input] chunk size %" PRId64
                " exceeds the %lld-byte CPE formatting buffer; reduce -K\n",
                chunk_bytes, (long long)SWBWA_CPE_FORMAT_BUFFER_BYTES);
        errno = E2BIG;
        return -1;
    }

    *file_size_out = file_size;
    *chunk_bytes_out = chunk_bytes;
    return 0;
}

#if SWBWA_USE_MPI
static int64_t find_fastq_boundary(FILE *file, int64_t nominal,
                                   int64_t file_size)
{
    char *header = NULL, *sequence = NULL, *plus = NULL, *quality = NULL;
    size_t header_cap = 0, sequence_cap = 0, plus_cap = 0, quality_cap = 0;
    ssize_t header_len, sequence_len, plus_len, quality_len;
    int64_t result = -1;
    int previous;

    if (nominal <= 0) return 0;
    if (nominal >= file_size) return file_size;
    if (fseeko(file, (off_t)(nominal - 1), SEEK_SET) != 0) return -1;

    previous = fgetc(file);
    if (previous == EOF) return file_size;
    if (previous != '\n' && getline(&header, &header_cap, file) < 0) {
        result = file_size;
        goto done;
    }

    for (;;) {
        off_t candidate = ftello(file);
        off_t after_header;

        if (candidate < 0) goto done;
        if ((int64_t)candidate >= file_size) {
            result = file_size;
            goto done;
        }

        header_len = getline(&header, &header_cap, file);
        if (header_len < 0) {
            result = file_size;
            goto done;
        }
        after_header = ftello(file);
        if (after_header < 0) goto done;

        if (header[0] == '@') {
            sequence_len = getline(&sequence, &sequence_cap, file);
            plus_len = getline(&plus, &plus_cap, file);
            quality_len = getline(&quality, &quality_cap, file);
            if (fastq_record_is_valid(header, header_len,
                                      sequence, sequence_len,
                                      plus, plus_len,
                                      quality, quality_len)) {
                result = (int64_t)candidate;
                goto done;
            }
        }

        if (fseeko(file, after_header, SEEK_SET) != 0) goto done;
    }

done:
    /* Buffers allocated by getline, as in fastq_record_buffer_destroy. */
    (free)(header);
    (free)(sequence);
    (free)(plus);
    (free)(quality);
    return result;
}
#endif

#if SWBWA_USE_MPI
/* Only the no -I path needs exact pair batches.  Send boundary metadata,
 * never reads. Both plain mates already share a byte layout in this reader. */
static int scan_pair_batches(const char *r1, const char *r2, int64_t target,
                             int64_t **bytes, int64_t **records)
{
    FILE *a = swbwa_io_fopen(r1, "rb"), *b = swbwa_io_fopen(r2, "rb");
    swbwa_fastq_record_buffer_t buf = {0};
    int count = 0, capacity = 0, result = -1, eof = 0;
    int64_t n = 0, pos = 0, bases = 0;

    if (!a || !b) goto done;
    for (;;) {
        if (!count || bases >= target || eof) {
            if (count == capacity) {
                if (capacity > INT_MAX / 2) goto done;
                capacity = capacity ? capacity * 2 : 64;
                int64_t *p = realloc(*bytes, sizeof(**bytes) * capacity);
                if (!p) goto done;
                *bytes = p;
                p = realloc(*records, sizeof(**records) * capacity);
                if (!p) goto done;
                *records = p;
            }
            (*bytes)[count] = pos;
            (*records)[count++] = n;
            if (eof) break;
            bases = 0;
        }
        int64_t start, end2, len1, len2;
        int first = read_fastq_record(a, r1, &buf, &start, &pos, &len1);
        int second = read_fastq_record(b, r2, &buf, &start, &end2, &len2);
        if (first < 0 || first != second) goto done;
        if (!first) {
            if (bases == 0) break;
            eof = 1; /* append the short final batch */
            continue;
        }
        ++n;
        if (pos != end2 || !len1 || !len2 ||
            pos - (*bytes)[count - 1] > SWBWA_CPE_FORMAT_BUFFER_BYTES ||
            n - (*records)[count - 1] > SWBWA_MAX_READS_PER_BATCH / 2) {
            fprintf(stderr, "[E::MPI input] incompatible mates or oversized PE batch at byte %" PRId64 "\n", pos);
            goto done;
        }
        bases += len1 + len2;
    }
    result = count;
done:
    fastq_record_buffer_destroy(&buf);
    if (a) fclose(a);
    if (b) fclose(b);
    return result;
}

static int64_t pair_batch_index(const char *r1, const char *r2, int64_t target,
                                int64_t **bytes, int64_t **records)
{
    int count = mpi_rank == 0 ? scan_pair_batches(r1, r2, target, bytes, records) : 0;
    if (MPI_Bcast(&count, 1, MPI_INT, 0, MPI_COMM_WORLD) != MPI_SUCCESS || count < 1)
        return -1;
    if (mpi_rank != 0) {
        *bytes = malloc(sizeof(**bytes) * count);
        *records = malloc(sizeof(**records) * count);
        if (!*bytes || !*records) swbwa_mpi_abort("cannot allocate PE batch index");
    }
    if (MPI_Bcast(*bytes, count, MPI_INT64_T, 0, MPI_COMM_WORLD) != MPI_SUCCESS ||
        MPI_Bcast(*records, count, MPI_INT64_T, 0, MPI_COMM_WORLD) != MPI_SUCCESS)
        return -1;
    return count - 1;
}

/* Balance bytes, not chunk counts: the scheduler may split its head and tail. */
static int index_cut(const int64_t *edges, int chunks, int rank)
{
    int lo = 0, hi = chunks;
    int64_t size = edges[chunks];
    int64_t target = size / mpi_size * rank + size % mpi_size * rank / mpi_size;
    if (rank == mpi_size) return chunks;
    while (lo < hi) {
        int mid = lo + (hi - lo) / 2;
        if (edges[mid] < target) lo = mid + 1;
        else hi = mid;
    }
    return lo;
}

/* Walk a record-aligned stripe once. Snap all interior cuts to the next
 * header without seeking per chunk or calling ftello/getline per record. */
static int scan_index_stripe(FILE *file, int64_t pos, int64_t end, int64_t file_size,
                             int64_t *edges, int64_t *counts, int first, int last)
{
    const size_t capacity = 2u << 20;
    char *block;
    int next = first + 1, line = 0, status = -1;
    int64_t records = 0, length = 0, trailing_cr = 0, bases = 0;

    while (next <= last && edges[next] <= pos)
        edges[next++] = pos;
    if (pos == end) return next == last + 1 ? 0 : -1;
    if (fseeko(file, (off_t)pos, SEEK_SET) != 0) return -1;
    block = malloc(capacity);
    if (!block) return -1;
    while (pos < end) {
        size_t want = end - pos < (int64_t)capacity ? (size_t)(end - pos) : capacity;
        if (fread(block, 1, want, file) != want) goto done;
        const char *p = block, *limit = block + want;
        while (p < limit) {
            if (!length && ((line == 0 && *p != '@') || (line == 2 && *p != '+')))
                goto done;
            const char *nl = memchr(p, '\n', limit - p);
            const char *stop = nl ? nl : limit;
            const char *trim = stop;
            while (trim > p && trim[-1] == '\r') --trim;
            trailing_cr = (trim == p ? trailing_cr : 0) + (stop - trim);
            length += stop - p;
            pos += stop - p + (nl != NULL);
            p = nl ? nl + 1 : limit;
            if (!nl && pos != file_size) break;
            if (line == 1) bases = length - trailing_cr;
            if (line == 3 && bases != length - trailing_cr) goto done;
            length = trailing_cr = 0;
            line = (line + 1) % 4;
            if (line != 0) continue;

            ++records;
            while (next <= last && edges[next] <= pos) {
                edges[next] = pos;
                counts[next++] = records;
                records = 0;
            }
        }
    }
    if (line == 0 && !length && !records && next == last + 1) status = 0;
done:
    free(block);
    return status;
}

static int distributed_record_offsets(FILE *file, const char *path,
                                      int64_t *edges, int chunks, int64_t *offsets)
{
    const int first = index_cut(edges, chunks, mpi_rank);
    const int last = index_cut(edges, chunks, mpi_rank + 1);
    const int64_t size = edges[chunks];
    int failed = 0, any_failed;
    memset(offsets, 0, (size_t)(chunks + 1) * sizeof(*offsets));
    if (first < last && size) {
        int64_t begin = file ? find_fastq_boundary(file, edges[first], size) : -1;
        int64_t end = file ? find_fastq_boundary(file, edges[last], size) : -1;
        if (begin < 0 || end < begin ||
            scan_index_stripe(file, begin, end, size, edges, offsets, first, last) != 0) {
            fprintf(stderr, "[E::MPI input rank %d] cannot index FASTQ '%s' in bytes "
                    "[%" PRId64 ", %" PRId64 ")\n", mpi_rank, path, begin, end);
            failed = 1;
        }
    }
    /* Only the owner contributes each right edge and its chunk's record count.
     * Even an empty stripe or a local read error must reach the collective. */
    if (MPI_Allreduce(&failed, &any_failed, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD) != MPI_SUCCESS ||
        any_failed) return -1;
    memset(edges, 0, (size_t)(first + 1) * sizeof(*edges));
    memset(edges + last + 1, 0, (size_t)(chunks - last) * sizeof(*edges));
    if (MPI_Allreduce(MPI_IN_PLACE, edges, chunks + 1, MPI_INT64_T, MPI_MAX,
                      MPI_COMM_WORLD) != MPI_SUCCESS ||
        MPI_Allreduce(MPI_IN_PLACE, offsets, chunks + 1, MPI_INT64_T, MPI_SUM,
                      MPI_COMM_WORLD) != MPI_SUCCESS)
        return -1;
    for (int i = 1; i <= chunks; ++i) {
        if (edges[i] < edges[i - 1]) return -1;
        offsets[i] += offsets[i - 1];
    }
    return edges[chunks] == size ? 0 : -1;
}

#endif

int swbwa_mpi_init(int *argc, char ***argv)
{
#if SWBWA_USE_MPI
    int provided;
    int rc;

#ifdef __sw_host__
    /* SWCH otherwise may spin in MPID_Abort for debugger attachment instead
     * of terminating a failed job. This option is read during MPI_Init. */
    if (setenv("SWCH_HANG_WHEN_ERROR", "0", 1) != 0) {
        fprintf(stderr, "[E::MPI] cannot disable SWCH error hang: %s\n",
                strerror(errno));
        return -1;
    }
#endif
    rc = MPI_Init_thread(argc, argv, MPI_THREAD_MULTIPLE, &provided);

    if (rc != MPI_SUCCESS) return -1;
    mpi_initialized = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &mpi_size);
    if (provided < MPI_THREAD_MULTIPLE) {
        if (mpi_rank == 0)
            fprintf(stderr,
                    "[E::MPI] MPI_THREAD_MULTIPLE is required,"
                    " but MPI provided thread level %d\n",
                    provided);
        MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
        return -1;
    }
#else
    (void)argc;
    (void)argv;
    mpi_initialized = 1;
#endif
    return 0;
}

void swbwa_mpi_finalize(void)
{
#if SWBWA_USE_MPI
    if (progress_thread.started) swbwa_mpi_progress_thread_stop();
    if (mpi_initialized) MPI_Finalize();
#endif
    mpi_initialized = 0;
}

int swbwa_mpi_rank(void)
{
    return mpi_rank;
}

int swbwa_mpi_size(void)
{
    return mpi_size;
}

int swbwa_mpi_is_root(void)
{
    return mpi_rank == 0;
}

int swbwa_mpi_barrier(void)
{
#if SWBWA_USE_MPI
    int result;

    result = MPI_Barrier(MPI_COMM_WORLD);
    if (result != MPI_SUCCESS) {
        errno = EIO;
        return -1;
    }
#endif
    return 0;
}

int swbwa_mpi_progress(void)
{
#if SWBWA_USE_MPI
    int flag;
    int result;
    MPI_Status status;

    result = MPI_Iprobe(MPI_ANY_SOURCE, MPI_ANY_TAG, MPI_COMM_WORLD,
                        &flag, &status);
    if (result != MPI_SUCCESS) {
        errno = EIO;
        return -1;
    }
#endif
    return 0;
}

int swbwa_mpi_progress_thread_start(int debug_enabled)
{
#if SWBWA_USE_MPI
    int result;

    pthread_mutex_lock(&progress_thread.mutex);
    if (progress_thread.started) {
        pthread_mutex_unlock(&progress_thread.mutex);
        errno = EALREADY;
        return -1;
    }
    progress_thread.progress_calls = 0;
    progress_thread.calls_over_1ms = 0;
    progress_thread.calls_over_10ms = 0;
    progress_thread.calls_over_100ms = 0;
    progress_thread.calls_over_1s = 0;
    progress_thread.progress_seconds = 0.0;
    progress_thread.progress_max_seconds = 0.0;
    progress_thread.lifetime_seconds = 0.0;
    progress_thread.probe_batch = 1;
    progress_thread.phase = PROGRESS_READING;
    progress_thread.reader_done_at = 0;
    progress_thread.pipeline_done_at = 0;
    progress_thread.cleanup_seconds = 0;
    progress_thread.drain_calls = 0;
    progress_thread.cleanup_calls = 0;
    progress_thread.drain_pauses = 0;
    progress_thread.drain_yields = 0;
    progress_thread.pressure_until = 0;
    progress_thread.pressure_yields = 0;
    progress_thread.sustained_yields = 0;
    progress_thread.pressure_cap = 0;
    progress_thread.pressure_probes = 0;
    progress_thread.pressure_calls = 0;
    progress_thread.peak_extra = 0;
    progress_thread.pressure_episodes = 0;
    progress_thread.pressure_seconds = 0;
    progress_thread.pause_seconds = 0;
#if SWBWA_OUTPUT_MODE == SWBWA_OUTPUT_SINGLE_ORDERED
    progress_thread.probe_batch = swbwa_output_ordered_progress_batch();
    if (ordered_pressure_cap(progress_thread.probe_batch, &progress_thread.pressure_cap) != 0) {
        pthread_mutex_unlock(&progress_thread.mutex);
        return -1;
    }
#endif
    progress_thread.debug_enabled = debug_enabled != 0;
    progress_thread.stop_requested = 0;
    progress_thread.failed = 0;
    progress_thread.started = 1;
    pthread_mutex_unlock(&progress_thread.mutex);

    result = pthread_create(&progress_thread.thread, NULL,
                            mpi_progress_thread_main, NULL);
    if (result != 0) {
        pthread_mutex_lock(&progress_thread.mutex);
        progress_thread.started = 0;
        pthread_mutex_unlock(&progress_thread.mutex);
        errno = result;
        return -1;
    }
#else
    (void)debug_enabled;
#endif
    return 0;
}

void swbwa_mpi_progress_prefix_pressure(void)
{
#if SWBWA_USE_MPI && SWBWA_OUTPUT_MODE == SWBWA_OUTPUT_SINGLE_ORDERED
    /* Renew the local signal without refilling the transient budget. */
    pthread_mutex_lock(&progress_thread.mutex);
    if (progress_thread.started && progress_thread.probe_batch > 1 &&
        progress_thread.phase == PROGRESS_READING)
        progress_thread.pressure_until = mpi_progress_now() + prefix_hint_seconds;
    pthread_mutex_unlock(&progress_thread.mutex);
#endif
}

void swbwa_mpi_progress_reader_done(void)
{
#if SWBWA_USE_MPI && SWBWA_OUTPUT_MODE == SWBWA_OUTPUT_SINGLE_ORDERED
    pthread_mutex_lock(&progress_thread.mutex);
    if (progress_thread.started && progress_thread.phase == PROGRESS_READING) {
        progress_thread.reader_done_at = mpi_progress_now();
        progress_thread.phase = PROGRESS_DRAINING;
    }
    pthread_mutex_unlock(&progress_thread.mutex);
#endif
}

void swbwa_mpi_progress_pipeline_done(void)
{
#if SWBWA_USE_MPI && SWBWA_OUTPUT_MODE == SWBWA_OUTPUT_SINGLE_ORDERED
    pthread_mutex_lock(&progress_thread.mutex);
    if (progress_thread.started && progress_thread.phase != PROGRESS_CLEANUP) {
        progress_thread.pipeline_done_at = mpi_progress_now();
        progress_thread.phase = PROGRESS_CLEANUP;
    }
    pthread_mutex_unlock(&progress_thread.mutex);
#endif
}

int swbwa_mpi_progress_thread_active(void)
{
#if SWBWA_USE_MPI
    int active;

    pthread_mutex_lock(&progress_thread.mutex);
    active = progress_thread.started && !progress_thread.stop_requested &&
             !progress_thread.failed;
    pthread_mutex_unlock(&progress_thread.mutex);
    return active;
#else
    return 0;
#endif
}

int swbwa_mpi_progress_thread_stop(void)
{
#if SWBWA_USE_MPI
    int failed;
    int result;

    pthread_mutex_lock(&progress_thread.mutex);
    if (!progress_thread.started) {
        pthread_mutex_unlock(&progress_thread.mutex);
        return 0;
    }
    progress_thread.stop_requested = 1;
    pthread_mutex_unlock(&progress_thread.mutex);

    result = pthread_join(progress_thread.thread, NULL);
    if (result != 0) {
        errno = result;
        return -1;
    }
    pthread_mutex_lock(&progress_thread.mutex);
    failed = progress_thread.failed;
    progress_thread.started = 0;
    pthread_mutex_unlock(&progress_thread.mutex);
    if (failed) {
        errno = EIO;
        return -1;
    }
#endif
    return 0;
}

void swbwa_mpi_progress_thread_report(void)
{
#if SWBWA_USE_MPI
    if (!progress_thread.debug_enabled) return;
    swbwa_mpi_print_rank_ordered(mpi_progress_thread_report_body);
#endif
}

static int private_reports;

int swbwa_mpi_reports_begin(int private_log)
{
#if SWBWA_USE_MPI
    /* All ranks must take the same branch around the printing barriers. */
    if (MPI_Allreduce(&private_log, &private_reports, 1, MPI_INT, MPI_MIN,
                      MPI_COMM_WORLD) != MPI_SUCCESS)
        swbwa_mpi_abort("failed to agree on rank log destinations");
#else
    private_reports = private_log;
#endif
    return private_reports;
}

void swbwa_mpi_reports_end(void)
{
    private_reports = 0;
}

void swbwa_mpi_print_rank_ordered(void (*printer)(void))
{
    if (printer == NULL) return;
#if SWBWA_USE_MPI
    if (private_reports) {
        printer();
        fflush(stderr);
        return;
    }
    {
        int rank;

        for (rank = 0; rank < mpi_size; ++rank) {
            MPI_Barrier(MPI_COMM_WORLD);
            if (mpi_rank == rank) {
                printer();
                fflush(stderr);
            }
        }
        MPI_Barrier(MPI_COMM_WORLD);
    }
#else
    printer();
#endif
}

void swbwa_mpi_abort(const char *message)
{
    if (message != NULL)
        fprintf(stderr, "[E::MPI rank %d] %s\n", mpi_rank, message);
#if SWBWA_USE_MPI
    if (mpi_initialized) MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
#endif
    exit(EXIT_FAILURE);
}

int swbwa_mpi_fastq_range(const char *read1_path, const char *read2_path,
                          int64_t pair_bases, swbwa_fastq_range_t *range)
{
#if SWBWA_USE_MPI
    int status = 0;
    int64_t *boundaries = NULL;
    int64_t file_size = 0;
    int64_t *record_offsets = NULL;
    const int exact = SWBWA_MPI_EXACT_READ_INDEX || !read2_path;
    if (pair_bases && read2_path) {
        int64_t n = pair_batch_index(read1_path, read2_path, pair_bases,
                                     &boundaries, &record_offsets);
        if (n >= 0) {
            int64_t first = n * mpi_rank / mpi_size;
            int64_t end = n * (mpi_rank + 1) / mpi_size;
            range->chunk_id = -1;
            range->start = boundaries[first];
            range->end = boundaries[end];
            range->file_size = boundaries[n];
            range->first_record = record_offsets[first];
            range->record_count = record_offsets[end] - range->first_record;
        }
        free(boundaries);
        free(record_offsets);
        return n < 0 ? -1 : 0;
    }

    if (mpi_rank == 0) {
        int i;
        FILE *file = NULL;

        file_size = fastq_file_size(read1_path);
        if (file_size < 0) status = -1;
        if (status == 0 && read2_path != NULL) {
            int64_t mate_size = fastq_file_size(read2_path);
            if (mate_size < 0) {
                status = -1;
            } else if (mate_size != file_size) {
                fprintf(stderr,
                        "[E::MPI input] paired FASTQ sizes differ: %" PRId64
                        " != %" PRId64 "\n", file_size, mate_size);
                status = -1;
            }
        }

        if (status == 0) {
            boundaries = calloc((size_t)mpi_size + 1, sizeof(*boundaries));
            if (!exact) file = swbwa_io_fopen(read1_path, "rb");
            if (boundaries == NULL || (!exact && file == NULL)) {
                fprintf(stderr, "[E::MPI input] cannot prepare FASTQ boundaries: %s\n",
                        strerror(errno));
                status = -1;
            }
        }

        if (status == 0) {
            boundaries[0] = 0;
            boundaries[mpi_size] = file_size;
            for (i = 1; i < mpi_size; ++i) {
                int64_t nominal = (file_size / mpi_size) * i +
                                  (file_size % mpi_size) * i / mpi_size;
                boundaries[i] = exact ? nominal : find_fastq_boundary(file, nominal, file_size);
                if (boundaries[i] < 0) {
                    fprintf(stderr,
                            "[E::MPI input] cannot locate FASTQ boundary near byte %" PRId64 "\n",
                            nominal);
                    status = -1;
                    break;
                }
                if (boundaries[i] < boundaries[i - 1])
                    boundaries[i] = boundaries[i - 1];
            }
        }
        if (file != NULL) fclose(file);
    }

    MPI_Bcast(&status, 1, MPI_INT, 0, MPI_COMM_WORLD);
    if (status != 0) {
        free(boundaries);
        free(record_offsets);
        return -1;
    }
    MPI_Bcast(&file_size, 1, MPI_INT64_T, 0, MPI_COMM_WORLD);
    if (mpi_rank != 0) {
        boundaries = malloc(((size_t)mpi_size + 1) * sizeof(*boundaries));
        if (boundaries == NULL) swbwa_mpi_abort("cannot allocate FASTQ boundary table");
    }
    if (MPI_Bcast(boundaries, mpi_size + 1, MPI_INT64_T, 0, MPI_COMM_WORLD) != MPI_SUCCESS)
        status = -1;
    if (status == 0 && exact) {
        FILE *file = swbwa_io_fopen(read1_path, "rb");
        record_offsets = malloc(((size_t)mpi_size + 1) * sizeof(*record_offsets));
        if (!record_offsets) swbwa_mpi_abort("cannot allocate FASTQ record-offset table");
        status = distributed_record_offsets(file, read1_path, boundaries, mpi_size, record_offsets);
        if (file) fclose(file);
    }
    if (status != 0) {
        free(boundaries);
        free(record_offsets);
        return -1;
    }

    range->chunk_id = -1;
    range->start = boundaries[mpi_rank];
    range->end = boundaries[mpi_rank + 1];
    range->file_size = file_size;

    range->first_record = exact ? record_offsets[mpi_rank] : 0;
    range->record_count = exact ? record_offsets[mpi_rank + 1] - range->first_record : 0;
    free(record_offsets);
    free(boundaries);
#else
    int64_t file_size;

    (void)read2_path;
    (void)pair_bases;
    file_size = fastq_file_size(read1_path);
    if (file_size < 0) return -1;
    range->chunk_id = -1;
    range->start = 0;
    range->end = file_size;
    range->file_size = file_size;
    range->first_record = 0;
    range->record_count = 0;
#endif
    return 0;
}

#if SWBWA_USE_MPI && \
    SWBWA_MPI_INPUT_MODE == SWBWA_MPI_INPUT_DYNAMIC
static int64_t chunk_nominal_offset(int64_t index)
{
    int64_t tail_index;
    int64_t fine_index;

    if (index <= 0) return 0;
    if (index >= chunk_scheduler.chunk_count)
        return chunk_scheduler.file_size;

    if (index <= 2 * chunk_scheduler.split_head)
        return index * (chunk_scheduler.chunk_bytes / 2);
    index -= chunk_scheduler.split_head;
    if (index <= chunk_scheduler.body_chunk_count)
        return index * chunk_scheduler.chunk_bytes;

    tail_index = index - chunk_scheduler.body_chunk_count;
    if (tail_index <= chunk_scheduler.medium_chunk_count)
        return chunk_scheduler.tail_start +
               tail_index * chunk_scheduler.micro_chunk_bytes;

    fine_index = tail_index - chunk_scheduler.medium_chunk_count;
    return chunk_scheduler.fine_start +
           fine_index * chunk_scheduler.fine_chunk_bytes;
}

static int parse_scheduler_fine_tail_waves(void)
{
    const char *value = getenv("SWBWA_MPI_FINE_TAIL_WAVES");
    char *end = NULL;
    long waves;

    if (value == NULL || *value == '\0')
        return SWBWA_MPI_DEFAULT_FINE_TAIL_WAVES;

    errno = 0;
    waves = strtol(value, &end, 10);
    if (errno == ERANGE || end == value || *end != '\0' ||
        waves < 0 || waves > 1024) {
        if (mpi_rank == 0)
            fprintf(stderr,
                    "[E::MPI input] invalid SWBWA_MPI_FINE_TAIL_WAVES='%s'\n",
                    value);
        errno = EINVAL;
        return -1;
    }
    return (int)waves;
}

static int scheduler_chunk_range(int64_t index, swbwa_fastq_range_t *range)
{
    int64_t nominal_start;
    int64_t nominal_end;

    if (index < 0 || index >= chunk_scheduler.chunk_count || range == NULL) {
        errno = EINVAL;
        return -1;
    }
    nominal_start = nominal_end = 0;

    memset(range, 0, sizeof(*range));
    if (chunk_scheduler.chunk_boundaries != NULL) {
        range->start = chunk_scheduler.chunk_boundaries[index];
        range->end = chunk_scheduler.chunk_boundaries[index + 1];
    } else {
        nominal_start = chunk_nominal_offset(index);
        nominal_end = chunk_nominal_offset(index + 1);
        range->start = find_fastq_boundary(chunk_scheduler.boundary_file,
                                           nominal_start,
                                           chunk_scheduler.file_size);
        range->end = find_fastq_boundary(chunk_scheduler.boundary_file,
                                         nominal_end,
                                         chunk_scheduler.file_size);
    }
    if (range->start < 0 || range->end < range->start) {
        fprintf(stderr,
                "[E::MPI input rank %d] cannot align FASTQ chunk %" PRId64
                " near bytes [%" PRId64 ", %" PRId64 ")\n",
                mpi_rank, index, nominal_start, nominal_end);
        return -1;
    }
    range->file_size = chunk_scheduler.file_size;
    range->chunk_id = index;
    if (chunk_scheduler.record_offsets != NULL) {
        range->first_record = chunk_scheduler.record_offsets[index];
        range->record_count = chunk_scheduler.record_offsets[index + 1] -
                              chunk_scheduler.record_offsets[index];
    }
    return 0;
}

static int build_exact_chunk_index(void)
{
    int value_count;
    int local_status;
    int global_status = 0;

    if (chunk_scheduler.chunk_count >= INT_MAX) {
        errno = EOVERFLOW;
        return -1;
    }
    value_count = (int)chunk_scheduler.chunk_count + 1;
    chunk_scheduler.chunk_boundaries = calloc(
        (size_t)value_count,
        sizeof(*chunk_scheduler.chunk_boundaries));
    if (!chunk_scheduler.global_tickets)
        chunk_scheduler.record_offsets = calloc((size_t)value_count, sizeof(int64_t));
    local_status = !chunk_scheduler.chunk_boundaries ||
                   (!chunk_scheduler.global_tickets && !chunk_scheduler.record_offsets);
    if (MPI_Allreduce(&local_status, &global_status, 1, MPI_INT, MPI_MAX,
                      MPI_COMM_WORLD) != MPI_SUCCESS || global_status != 0)
        return -1;

    /* FIFO tickets guarantee that every predecessor has already been claimed.
     * Probe record boundaries only. Collapse empty slices so every prefix slot
     * has exactly one producer, even when a record spans multiple cuts. */
    if (chunk_scheduler.global_tickets) {
        int64_t *edges = chunk_scheduler.chunk_boundaries;
        for (int64_t i = mpi_rank; i < value_count; i += mpi_size) {
            edges[i] = find_fastq_boundary(chunk_scheduler.boundary_file,
                                           chunk_nominal_offset(i), chunk_scheduler.file_size);
            if (edges[i] < 0) local_status = 1;
        }
        if (MPI_Allreduce(&local_status, &global_status, 1, MPI_INT, MPI_MAX,
                          MPI_COMM_WORLD) != MPI_SUCCESS || global_status ||
            MPI_Allreduce(MPI_IN_PLACE, edges, value_count, MPI_INT64_T, MPI_MAX,
                          MPI_COMM_WORLD) != MPI_SUCCESS)
            return -1;
        int n = 0;
        for (int i = 1; i < value_count; ++i) {
            if (edges[i] < edges[n]) return -1;
            if (edges[i] > edges[n]) edges[++n] = edges[i];
        }
        chunk_scheduler.chunk_count = n;
        chunk_scheduler.online_index = 1;
        return 0;
    }
    /* Independent ticket queues can claim predecessors out of order. */
    for (int i = 0; i < value_count; ++i)
        chunk_scheduler.chunk_boundaries[i] = chunk_nominal_offset(i);
    return distributed_record_offsets(chunk_scheduler.boundary_file,
                                      chunk_scheduler.read1_path,
                                      chunk_scheduler.chunk_boundaries, value_count - 1,
                                      chunk_scheduler.record_offsets);
}

int swbwa_mpi_fastq_scheduler_open(const char *read1_path,
                                   const char *read2_path,
                                   int64_t bytes_per_cg, int64_t pair_bases,
                                   int debug_enabled,
                                   swbwa_fastq_range_t *assigned_range,
                                   int64_t *chunk_count)
{
    int local_status;
    int requested_tail_percent;
    int requested_fine_tail_waves;

    if (chunk_scheduler.opened || assigned_range == NULL ||
        chunk_count == NULL || bytes_per_cg <= 0) {
        errno = EINVAL;
        return -1;
    }
    memset(&chunk_scheduler, 0, sizeof(chunk_scheduler));
    chunk_scheduler.read1_path = read1_path;
    {
        const char *mode = getenv("SWBWA_MPI_TICKET_MODE");
        int local_mode = SWBWA_OUTPUT_MODE == SWBWA_OUTPUT_SINGLE_ORDERED;
        int min_mode, max_mode;

        if (mode != NULL && strcmp(mode, "global") == 0) local_mode = 1;
        else if (mode != NULL) local_mode = strcmp(mode, "distributed") == 0 ? 0 : -1;
        if (SWBWA_OUTPUT_MODE == SWBWA_OUTPUT_SINGLE_ORDERED && local_mode != 1)
            local_mode = -1;
        if (MPI_Allreduce(&local_mode, &min_mode, 1, MPI_INT, MPI_MIN,
                          MPI_COMM_WORLD) != MPI_SUCCESS ||
            MPI_Allreduce(&local_mode, &max_mode, 1, MPI_INT, MPI_MAX,
                          MPI_COMM_WORLD) != MPI_SUCCESS)
            return -1;
        if (min_mode < 0 || min_mode != max_mode) {
            if (mpi_rank == 0)
                fprintf(stderr, "[E::MPI input] SWBWA_MPI_TICKET_MODE must be "
                        "distributed or global and identical on all ranks; "
                        "single_ordered requires global\n");
            errno = EINVAL;
            return -1;
        }
        chunk_scheduler.global_tickets = local_mode;
        if (mpi_rank == 0 && debug_enabled)
            fprintf(stderr, "[MPI input tickets] mode=%s\n",
                    local_mode ? "global" : "distributed");
    }
    chunk_scheduler.debug_enabled = debug_enabled != 0;
    local_status = swbwa_fastq_chunk_bytes(
        read1_path, read2_path, bytes_per_cg, &chunk_scheduler.file_size,
        &chunk_scheduler.chunk_bytes) != 0;
    requested_tail_percent = swbwa_tail_setting();
    requested_fine_tail_waves = parse_scheduler_fine_tail_waves();
    if (requested_tail_percent < SWBWA_TAIL_AUTO && mpi_rank == 0)
        fprintf(stderr, "[E::MPI input] invalid SWBWA_MPI_TAIL_PERCENT\n");
    if (requested_tail_percent < SWBWA_TAIL_AUTO || requested_fine_tail_waves < 0)
        local_status = 1;

    {
        int global_status = 0;
        int64_t local_values[5];
        int64_t min_values[5];
        int64_t max_values[5];

        if (MPI_Allreduce(&local_status, &global_status, 1, MPI_INT, MPI_MAX,
                          MPI_COMM_WORLD) != MPI_SUCCESS || global_status != 0)
            goto fail;
        local_values[0] = chunk_scheduler.file_size;
        local_values[1] = chunk_scheduler.chunk_bytes;
        local_values[2] = requested_tail_percent;
        local_values[3] = requested_fine_tail_waves;
        local_values[4] = read2_path ? pair_bases : -1;
        if (MPI_Allreduce(local_values, min_values, 5, MPI_INT64_T, MPI_MIN,
                          MPI_COMM_WORLD) != MPI_SUCCESS ||
            MPI_Allreduce(local_values, max_values, 5, MPI_INT64_T, MPI_MAX,
                          MPI_COMM_WORLD) != MPI_SUCCESS)
            goto fail;
        if (min_values[0] != max_values[0] ||
            min_values[1] != max_values[1] ||
            min_values[2] != max_values[2] ||
            min_values[3] != max_values[3] ||
            min_values[4] != max_values[4]) {
            if (mpi_rank == 0)
                fprintf(stderr,
                        "[E::MPI input] ranks disagree on FASTQ size, chunk"
                        " size, or tail scheduling parameters\n");
            errno = EINVAL;
            goto fail;
        }
    }

    if (pair_bases && read2_path) {
        chunk_scheduler.chunk_count = pair_batch_index(
            read1_path, read2_path, pair_bases,
            &chunk_scheduler.chunk_boundaries, &chunk_scheduler.record_offsets);
        if (chunk_scheduler.chunk_count < 0) goto fail;
        local_status = 0;
    } else if (chunk_scheduler.file_size != 0) {
        chunk_scheduler.tail_percent = mpi_size > 1 ? requested_tail_percent : 0;
        chunk_scheduler.fine_tail_waves = chunk_scheduler.tail_percent > 0 ? requested_fine_tail_waves : 0;

        if (chunk_scheduler.tail_percent == SWBWA_TAIL_AUTO) {
            swbwa_tail_plan_t plan = swbwa_rank_tail(chunk_scheduler.file_size,
                                                     chunk_scheduler.chunk_bytes, mpi_size, 0);
            chunk_scheduler.body_chunk_count = plan.body;
            chunk_scheduler.medium_chunk_count = plan.count - plan.body;
            chunk_scheduler.chunk_count = plan.count;
            chunk_scheduler.tail_start = plan.body == plan.count ? chunk_scheduler.file_size :
                (int64_t)plan.body * chunk_scheduler.chunk_bytes;
            chunk_scheduler.tail_bytes = chunk_scheduler.file_size - chunk_scheduler.tail_start;
            chunk_scheduler.micro_chunk_bytes = plan.count > plan.body ? plan.width : 0;
            chunk_scheduler.fine_start = chunk_scheduler.file_size;
            /* Start processing after half a chunk without moving the
             * steady-state or tail boundaries. */
            if (mpi_size > 1 && chunk_scheduler.chunk_bytes % 2 == 0 &&
                chunk_scheduler.body_chunk_count > 2LL * mpi_size) {
                chunk_scheduler.split_head = mpi_size;
                chunk_scheduler.chunk_count += chunk_scheduler.split_head;
                if (!mpi_rank && chunk_scheduler.debug_enabled)
                    fprintf(stderr, "[MPI input] half_head=%lld\n", 2LL * mpi_size);
            }
            if (!mpi_rank)
                fprintf(stderr, "[MPI rank tail] ranks=%d body=%lld pieces=%lld width=%lld\n",
                        mpi_size, (long long)plan.body, (long long)(plan.count - plan.body),
                        (long long)chunk_scheduler.micro_chunk_bytes);
        } else if (chunk_scheduler.tail_percent == 0) {
            chunk_scheduler.body_chunk_count =
                chunk_scheduler.file_size / chunk_scheduler.chunk_bytes +
                (chunk_scheduler.file_size % chunk_scheduler.chunk_bytes != 0);
            chunk_scheduler.tail_start = chunk_scheduler.file_size;
            chunk_scheduler.tail_bytes = 0;
            chunk_scheduler.micro_chunk_bytes = 0;
            chunk_scheduler.fine_start = chunk_scheduler.file_size;
            chunk_scheduler.fine_bytes = 0;
            chunk_scheduler.fine_chunk_bytes = 0;
            chunk_scheduler.chunk_count =
                chunk_scheduler.body_chunk_count;
        } else {
            int64_t tail_target =
                chunk_scheduler.file_size / 100 *
                    chunk_scheduler.tail_percent +
                chunk_scheduler.file_size % 100 *
                    chunk_scheduler.tail_percent / 100;
            int64_t medium_chunk_count;
            int64_t fine_chunk_count = 0;

            if (tail_target == 0) tail_target = 1;
            chunk_scheduler.micro_chunk_bytes =
                chunk_scheduler.chunk_bytes /
                SWBWA_MPI_MICRO_CHUNK_DIVISOR;
            if (chunk_scheduler.micro_chunk_bytes == 0)
                chunk_scheduler.micro_chunk_bytes = 1;
            chunk_scheduler.body_chunk_count =
                (chunk_scheduler.file_size - tail_target) /
                chunk_scheduler.chunk_bytes;
            chunk_scheduler.tail_start =
                chunk_scheduler.body_chunk_count *
                chunk_scheduler.chunk_bytes;
            chunk_scheduler.tail_bytes =
                chunk_scheduler.file_size - chunk_scheduler.tail_start;
            if (chunk_scheduler.fine_tail_waves == 0) {
                medium_chunk_count =
                    chunk_scheduler.tail_bytes /
                        chunk_scheduler.micro_chunk_bytes +
                    (chunk_scheduler.tail_bytes %
                        chunk_scheduler.micro_chunk_bytes != 0);
                chunk_scheduler.fine_start = chunk_scheduler.file_size;
                chunk_scheduler.fine_bytes = 0;
                chunk_scheduler.fine_chunk_bytes = 0;
            } else {
                int64_t fine_target;

                /* Subdivide only the final rank waves; keep earlier chunks
                 * large enough for efficient CPE execution. */
                if (chunk_scheduler.micro_chunk_bytes >
                    INT64_MAX / mpi_size /
                        chunk_scheduler.fine_tail_waves) {
                    errno = EOVERFLOW;
                    goto fail;
                }
                fine_target = chunk_scheduler.micro_chunk_bytes * mpi_size *
                              chunk_scheduler.fine_tail_waves;
                if (fine_target > chunk_scheduler.tail_bytes)
                    fine_target = chunk_scheduler.tail_bytes;
                medium_chunk_count =
                    (chunk_scheduler.tail_bytes - fine_target) /
                    chunk_scheduler.micro_chunk_bytes;
                chunk_scheduler.fine_start =
                    chunk_scheduler.tail_start +
                    medium_chunk_count *
                        chunk_scheduler.micro_chunk_bytes;
                chunk_scheduler.fine_bytes =
                    chunk_scheduler.file_size -
                    chunk_scheduler.fine_start;
                chunk_scheduler.fine_chunk_bytes =
                    chunk_scheduler.micro_chunk_bytes /
                    SWBWA_MPI_FINE_CHUNK_DIVISOR;
                if (chunk_scheduler.fine_chunk_bytes == 0)
                    chunk_scheduler.fine_chunk_bytes = 1;
                fine_chunk_count =
                    chunk_scheduler.fine_bytes /
                        chunk_scheduler.fine_chunk_bytes +
                    (chunk_scheduler.fine_bytes %
                        chunk_scheduler.fine_chunk_bytes != 0);
            }
            chunk_scheduler.medium_chunk_count = medium_chunk_count;
            if (chunk_scheduler.body_chunk_count >
                    INT64_MAX - medium_chunk_count ||
                chunk_scheduler.body_chunk_count + medium_chunk_count >
                    INT64_MAX - fine_chunk_count) {
                errno = EOVERFLOW;
                goto fail;
            }
            chunk_scheduler.chunk_count =
                chunk_scheduler.body_chunk_count + medium_chunk_count +
                fine_chunk_count;
        }
        chunk_scheduler.boundary_file = swbwa_io_fopen(read1_path, "rb");
        local_status = chunk_scheduler.boundary_file == NULL;
    } else {
        local_status = 0;
    }
    if (chunk_scheduler.debug_enabled && chunk_scheduler.chunk_count > 0) {
        if ((uint64_t)chunk_scheduler.chunk_count >
            SIZE_MAX / sizeof(*chunk_scheduler.claimed_chunk_ids) ||
            (uint64_t)chunk_scheduler.chunk_count >
            SIZE_MAX / sizeof(*chunk_scheduler.chunk_debug)) {
            errno = EOVERFLOW;
            local_status = 1;
        } else {
            chunk_scheduler.claimed_chunk_ids = malloc(
                (size_t)chunk_scheduler.chunk_count *
                sizeof(*chunk_scheduler.claimed_chunk_ids));
            chunk_scheduler.chunk_debug = calloc(
                (size_t)chunk_scheduler.chunk_count,
                sizeof(*chunk_scheduler.chunk_debug));
            if (chunk_scheduler.claimed_chunk_ids == NULL ||
                chunk_scheduler.chunk_debug == NULL)
                local_status = 1;
        }
    }

    {
        int global_status = 0;

        if (MPI_Allreduce(&local_status, &global_status, 1, MPI_INT, MPI_MAX,
                          MPI_COMM_WORLD) != MPI_SUCCESS || global_status != 0)
            goto fail;
    }

    if (!chunk_scheduler.chunk_boundaries && (SWBWA_MPI_EXACT_READ_INDEX || !read2_path)) {
        const double index_start = scheduler_debug_now();
        if (build_exact_chunk_index() != 0) goto fail;
        if (chunk_scheduler.debug_enabled && chunk_scheduler.online_index)
            fprintf(stderr, "[MPI online index rank %06d] chunks=%" PRId64 " boundaries_s=%.6f\n",
                    mpi_rank, chunk_scheduler.chunk_count, scheduler_debug_now() - index_start);
        else if (chunk_scheduler.debug_enabled)
            fprintf(stderr, "[MPI exact index rank %06d] records=%" PRId64 " index_s=%.6f\n",
                    mpi_rank, chunk_scheduler.record_offsets[chunk_scheduler.chunk_count],
                    scheduler_debug_now() - index_start);
        if (chunk_scheduler.boundary_file != NULL) {
            fclose(chunk_scheduler.boundary_file);
            chunk_scheduler.boundary_file = NULL;
        }
    }

    chunk_scheduler.local_ticket = 0;
    chunk_scheduler.next_queue = mpi_rank;
    {
        double start = scheduler_debug_now();

        if (MPI_Win_create(&chunk_scheduler.local_ticket,
                           sizeof(chunk_scheduler.local_ticket),
                           sizeof(chunk_scheduler.local_ticket), MPI_INFO_NULL,
                           MPI_COMM_WORLD,
                           &chunk_scheduler.ticket_window) != MPI_SUCCESS)
            goto fail;
        if (chunk_scheduler.debug_enabled)
            chunk_scheduler.setup_win_create_seconds +=
                scheduler_debug_now() - start;
    }
    {
        double start = scheduler_debug_now();

        if (MPI_Barrier(MPI_COMM_WORLD) != MPI_SUCCESS)
            goto fail_window;
        if (chunk_scheduler.debug_enabled)
            chunk_scheduler.setup_barrier_seconds +=
                scheduler_debug_now() - start;
    }

    if (chunk_scheduler.online_index) {
        size_t slots = mpi_rank == 0 ? (size_t)chunk_scheduler.chunk_count + 1 : 0;
        chunk_scheduler.prefix = slots ? calloc(slots, sizeof(int64_t)) : NULL;
        if (slots && !chunk_scheduler.prefix)
            swbwa_mpi_abort("cannot allocate FASTQ prefix slots");
        if (mpi_size > 1 &&
            (MPI_Win_create(chunk_scheduler.prefix, slots * sizeof(int64_t), sizeof(int64_t),
                            MPI_INFO_NULL, MPI_COMM_WORLD, &chunk_scheduler.prefix_window) != MPI_SUCCESS ||
             MPI_Win_lock_all(0, chunk_scheduler.prefix_window) != MPI_SUCCESS))
            swbwa_mpi_abort("cannot open FASTQ prefix window");
    }
    memset(assigned_range, 0, sizeof(*assigned_range));
    assigned_range->chunk_id = -1;
    assigned_range->file_size = chunk_scheduler.file_size;
    assigned_range->start = 0;
    assigned_range->end = chunk_scheduler.file_size;
    if (chunk_scheduler.record_offsets != NULL)
        assigned_range->record_count =
            chunk_scheduler.record_offsets[chunk_scheduler.chunk_count];
    *chunk_count = chunk_scheduler.chunk_count;
    chunk_scheduler.opened = 1;
    return 0;

fail_window:
    MPI_Win_free(&chunk_scheduler.ticket_window);
fail:
    if (chunk_scheduler.boundary_file != NULL)
        fclose(chunk_scheduler.boundary_file);
    free(chunk_scheduler.chunk_boundaries);
    free(chunk_scheduler.record_offsets);
    free(chunk_scheduler.claimed_chunk_ids);
    free(chunk_scheduler.chunk_debug);
    memset(&chunk_scheduler, 0, sizeof(chunk_scheduler));
    return -1;
}

int swbwa_mpi_fastq_online_index(void)
{
    return chunk_scheduler.opened && chunk_scheduler.online_index;
}

/* One immutable end ordinal per nonempty chunk. Never use fetch-add here:
 * the order in which reads finish need not match the file order. */
int64_t swbwa_mpi_fastq_publish_count(int64_t chunk, int64_t records)
{
    int64_t first = 0, end;
    if (!swbwa_mpi_fastq_online_index() || records <= 0 ||
        chunk < 0 || chunk >= chunk_scheduler.chunk_count)
        swbwa_mpi_abort("invalid online FASTQ count");
    const MPI_Win win = chunk_scheduler.prefix_window;
    if (mpi_size == 1) {
        first = chunk_scheduler.prefix[chunk];
        if (chunk && !first) swbwa_mpi_abort("missing local FASTQ prefix");
    } else if (chunk) {
        do {
            if (MPI_Fetch_and_op(NULL, &first, MPI_INT64_T, 0, chunk, MPI_NO_OP, win) != MPI_SUCCESS ||
                MPI_Win_flush(0, win) != MPI_SUCCESS)
                swbwa_mpi_abort("cannot read FASTQ prefix");
            if (!first) mpi_progress_pause();
        } while (!first);
    }
    if (first < 0 || first > INT64_MAX - records) swbwa_mpi_abort("FASTQ ordinal overflow");
    end = first + records;
    if (mpi_size == 1)
        chunk_scheduler.prefix[chunk + 1] = end;
    else if (MPI_Accumulate(&end, 1, MPI_INT64_T, 0, chunk + 1, 1, MPI_INT64_T,
                            MPI_REPLACE, win) != MPI_SUCCESS || MPI_Win_flush(0, win) != MPI_SUCCESS)
        swbwa_mpi_abort("cannot publish FASTQ prefix");
    return first;
}

int64_t swbwa_mpi_fastq_scheduler_chunk_bytes(void)
{
    return chunk_scheduler.chunk_bytes;
}

const char *swbwa_mpi_fastq_scheduler_ticket_mode(void)
{
    return chunk_scheduler.global_tickets ? "global" : "distributed";
}

int64_t swbwa_mpi_fastq_scheduler_chunk_count(void)
{
    return chunk_scheduler.opened ? chunk_scheduler.chunk_count : -1;
}

int swbwa_mpi_fastq_scheduler_tail_percent(void)
{
    return chunk_scheduler.tail_percent;
}

int64_t swbwa_mpi_fastq_scheduler_micro_chunk_bytes(void)
{
    return chunk_scheduler.micro_chunk_bytes;
}

int64_t swbwa_mpi_fastq_scheduler_fine_chunk_bytes(void)
{
    return chunk_scheduler.fine_chunk_bytes;
}

int swbwa_mpi_fastq_scheduler_fine_tail_waves(void)
{
    return chunk_scheduler.fine_tail_waves;
}

int swbwa_mpi_fastq_scheduler_next(swbwa_fastq_range_t *range)
{
    double next_start;

    if (!chunk_scheduler.opened || chunk_scheduler.ticket_window == MPI_WIN_NULL ||
        range == NULL) {
        errno = EINVAL;
        return -1;
    }
    next_start = scheduler_debug_now();
    if (chunk_scheduler.debug_enabled) ++chunk_scheduler.next_calls;
    if (chunk_scheduler.exhausted) {
        scheduler_debug_finish_next(next_start);
        return 0;
    }

    for (;;) {
        /* Queue q owns chunk IDs q, q + mpi_size, ... . */
        int start_queue = chunk_scheduler.next_queue;
        int queue_count = chunk_scheduler.global_tickets ? 1 : mpi_size;
        int claimed_valid_chunk = 0;
        int attempt;

        for (attempt = 0; attempt < queue_count; ++attempt) {
            const int queue = chunk_scheduler.global_tickets ? 0 :
                              (start_queue + attempt) % mpi_size;
            const int stride = chunk_scheduler.global_tickets ? 1 : mpi_size;
            const unsigned long long increment = 1;
            unsigned long long ticket = 0;
            int64_t index;
            int result;
            int unlock_result;
            int lock_succeeded;
            double rma_start = scheduler_debug_now();
            double operation_start;

            if (chunk_scheduler.debug_enabled) {
                ++chunk_scheduler.rma_attempts;
                if (queue != mpi_rank) ++chunk_scheduler.remote_attempts;
            }
            operation_start = scheduler_debug_now();
            result = MPI_Win_lock(MPI_LOCK_SHARED, queue, 0,
                                  chunk_scheduler.ticket_window);
            lock_succeeded = result == MPI_SUCCESS;
            if (chunk_scheduler.debug_enabled) {
                double operation_end = scheduler_debug_now();

                chunk_scheduler.win_lock_seconds +=
                    operation_end - operation_start;
                operation_start = operation_end;
            }
            if (result == MPI_SUCCESS) {
                result = MPI_Fetch_and_op(
                    &increment, &ticket, MPI_UNSIGNED_LONG_LONG, queue, 0,
                    MPI_SUM, chunk_scheduler.ticket_window);
                if (chunk_scheduler.debug_enabled)
                    chunk_scheduler.fetch_and_op_seconds +=
                        scheduler_debug_now() - operation_start;
            }
            if (lock_succeeded) {
                operation_start = scheduler_debug_now();
                unlock_result = MPI_Win_unlock(
                    queue, chunk_scheduler.ticket_window);
                if (chunk_scheduler.debug_enabled)
                    chunk_scheduler.win_unlock_seconds +=
                        scheduler_debug_now() - operation_start;
                if (result == MPI_SUCCESS) result = unlock_result;
            }
            if (chunk_scheduler.debug_enabled)
                chunk_scheduler.rma_seconds +=
                    scheduler_debug_now() - rma_start;

            if (result != MPI_SUCCESS) {
                errno = EIO;
                scheduler_debug_finish_next(next_start);
                return -1;
            }
            if (ticket >
                (unsigned long long)(INT64_MAX - queue) /
                    (unsigned long long)stride) {
                errno = EOVERFLOW;
                scheduler_debug_finish_next(next_start);
                return -1;
            }

            index = queue + (int64_t)ticket * stride;
            if (index >= chunk_scheduler.chunk_count) {
                if (chunk_scheduler.debug_enabled)
                    ++chunk_scheduler.out_of_range_tickets;
                continue;
            }

            claimed_valid_chunk = 1;
            chunk_scheduler.next_queue = (queue + 1) % mpi_size;
            {
                double boundary_start = scheduler_debug_now();
                int range_status = scheduler_chunk_range(index, range);

                if (chunk_scheduler.debug_enabled)
                    chunk_scheduler.boundary_seconds +=
                        scheduler_debug_now() - boundary_start;
                if (range_status != 0) {
                    scheduler_debug_finish_next(next_start);
                    return -1;
                }
            }
            if (range->start == range->end) {
#if SWBWA_OUTPUT_MODE == SWBWA_OUTPUT_SINGLE_ORDERED
                if (swbwa_output_ordered_skip(index) != 0) return -1;
#endif
                if (chunk_scheduler.debug_enabled)
                    ++chunk_scheduler.empty_chunks;
                break;
            }

            if (chunk_scheduler.debug_enabled) {
                swbwa_chunk_debug_t *debug_chunk =
                    &chunk_scheduler.chunk_debug[index];

                chunk_scheduler.claimed_chunk_ids[
                    chunk_scheduler.local_chunks] = index;
                debug_chunk->start = range->start;
                debug_chunk->end = range->end;
                debug_chunk->claimed = 1;
                if (queue != mpi_rank) ++chunk_scheduler.remote_chunks;
            }
            ++chunk_scheduler.local_chunks;
            chunk_scheduler.local_bytes += range->end - range->start;
            scheduler_debug_finish_next(next_start);
            return 1;
        }
        if (!claimed_valid_chunk) {
            chunk_scheduler.exhausted = 1;
            scheduler_debug_finish_next(next_start);
            return 0;
        }
    }
}

void swbwa_mpi_fastq_scheduler_record_stage2(int64_t chunk_id,
                                             int64_t records,
                                             double seconds)
{
    if (records > 0) chunk_scheduler.local_records += records;
    if (chunk_scheduler.debug_enabled &&
        chunk_id >= 0 && chunk_id < chunk_scheduler.chunk_count) {
        swbwa_chunk_debug_t *debug_chunk =
            &chunk_scheduler.chunk_debug[chunk_id];

        if (!debug_chunk->claimed) return;
        debug_chunk->records = records;
        debug_chunk->stage2_seconds = seconds;
        debug_chunk->completed = 1;
    }
}

void swbwa_mpi_fastq_scheduler_stats(int64_t *chunks, int64_t *records,
                                     int64_t *bytes)
{
    if (chunks != NULL) *chunks = chunk_scheduler.local_chunks;
    if (records != NULL) *records = chunk_scheduler.local_records;
    if (bytes != NULL) *bytes = chunk_scheduler.local_bytes;
}

static void print_scheduler_debug_time(const char *label, double seconds,
                                       int64_t calls, int indent)
{
    fprintf(stderr, "%*s%-42s %10.6f s", indent, "", label, seconds);
    if (calls > 0)
        fprintf(stderr, "  (%" PRId64 " calls, %9.3f us/call)",
                calls, seconds * 1.0e6 / calls);
    fputc('\n', stderr);
}

static void print_scheduler_debug_report_body(void)
{
    double local_next_seconds =
        chunk_scheduler.next_seconds -
        chunk_scheduler.rma_seconds -
        chunk_scheduler.boundary_seconds;
    double other_rma_seconds =
        chunk_scheduler.rma_seconds -
        chunk_scheduler.win_lock_seconds -
        chunk_scheduler.fetch_and_op_seconds -
        chunk_scheduler.win_unlock_seconds;
    double stage2_seconds = 0.0;
    double max_stage2_seconds = 0.0;
    int64_t completed_chunks = 0;
    int64_t max_stage2_chunk = -1;
    int64_t order;

    if (local_next_seconds < 0.0) local_next_seconds = 0.0;
    if (other_rma_seconds < 0.0) other_rma_seconds = 0.0;

    for (order = 0; order < chunk_scheduler.local_chunks; ++order) {
        int64_t chunk_id = chunk_scheduler.claimed_chunk_ids[order];
        const swbwa_chunk_debug_t *debug_chunk =
            &chunk_scheduler.chunk_debug[chunk_id];

        if (!debug_chunk->completed) continue;
        ++completed_chunks;
        stage2_seconds += debug_chunk->stage2_seconds;
        if (max_stage2_chunk < 0 ||
            debug_chunk->stage2_seconds > max_stage2_seconds) {
            max_stage2_seconds = debug_chunk->stage2_seconds;
            max_stage2_chunk = chunk_id;
        }
    }

    fprintf(stderr,
            "\n"
            "================ MPI Dynamic Scheduler Debug =================\n"
            "  MPI rank: %06d / %06d\n"
            "\n"
            "  Work summary\n"
            "    claimed chunks                               %12" PRId64 "\n"
            "    claimed from this rank's queue               %12" PRId64 "\n"
            "    claimed from another rank's queue            %12" PRId64 "\n"
            "    completed FASTQ records                      %12" PRId64 "\n"
            "    claimed input bytes                          %12" PRId64 "\n"
            "\n"
            "  Scheduler counters\n"
            "    scheduler_next calls                         %12" PRId64 "\n"
            "    RMA ticket attempts                          %12" PRId64 "\n"
            "    attempts against another rank's queue        %12" PRId64 "\n"
            "    tickets beyond the final chunk               %12" PRId64 "\n"
            "    empty aligned chunks                         %12" PRId64 "\n",
            mpi_rank, mpi_size,
            chunk_scheduler.local_chunks,
            chunk_scheduler.local_chunks - chunk_scheduler.remote_chunks,
            chunk_scheduler.remote_chunks,
            chunk_scheduler.local_records,
            chunk_scheduler.local_bytes,
            chunk_scheduler.next_calls,
            chunk_scheduler.rma_attempts,
            chunk_scheduler.remote_attempts,
            chunk_scheduler.out_of_range_tickets,
            chunk_scheduler.empty_chunks);

    fprintf(stderr, "\n  Scheduler timing\n");
    print_scheduler_debug_time(
        "MPI_Win_create (setup)",
        chunk_scheduler.setup_win_create_seconds, 1, 4);
    print_scheduler_debug_time(
        "MPI_Barrier after setup",
        chunk_scheduler.setup_barrier_seconds, 1, 4);
    print_scheduler_debug_time(
        "scheduler_next total",
        chunk_scheduler.next_seconds, chunk_scheduler.next_calls, 4);
    print_scheduler_debug_time(
        "RMA ticket path total",
        chunk_scheduler.rma_seconds, chunk_scheduler.rma_attempts, 6);
    print_scheduler_debug_time(
        "MPI_Win_lock",
        chunk_scheduler.win_lock_seconds,
        chunk_scheduler.rma_attempts, 8);
    print_scheduler_debug_time(
        "MPI_Fetch_and_op",
        chunk_scheduler.fetch_and_op_seconds,
        chunk_scheduler.rma_attempts, 8);
    print_scheduler_debug_time(
        "MPI_Win_unlock",
        chunk_scheduler.win_unlock_seconds,
        chunk_scheduler.rma_attempts, 8);
    print_scheduler_debug_time(
        "RMA call overhead (derived)",
        other_rma_seconds, chunk_scheduler.rma_attempts, 8);
    print_scheduler_debug_time(
        "align nominal offsets to FASTQ records",
        chunk_scheduler.boundary_seconds,
        chunk_scheduler.local_chunks + chunk_scheduler.empty_chunks, 6);
    print_scheduler_debug_time(
        "scheduler loop/bookkeeping (derived)",
        local_next_seconds, chunk_scheduler.next_calls, 6);

    fprintf(stderr, "\n  Scheduler teardown timing\n");
    print_scheduler_debug_time(
        "MPI_Barrier (wait for other ranks)",
        chunk_scheduler.close_barrier_seconds, 1, 4);
    print_scheduler_debug_time(
        "MPI_Win_free",
        chunk_scheduler.close_win_free_seconds, 1, 4);

    fprintf(stderr,
            "\n"
            "  Stage 2 by chunk\n"
            "    completed chunks                             %12" PRId64 "\n"
            "    accumulated stage 2                          %12.6f s\n"
            "    average stage 2 per chunk                    %12.6f s\n"
            "    slowest chunk                                %12" PRId64 "\n"
            "    slowest chunk stage 2                        %12.6f s\n"
            "\n"
            "    order   chunk  queue        byte range"
            "                       bytes      records   stage2(s)\n",
            completed_chunks,
            stage2_seconds,
            completed_chunks > 0 ? stage2_seconds / completed_chunks : 0.0,
            max_stage2_chunk,
            max_stage2_seconds);

    for (order = 0; order < chunk_scheduler.local_chunks; ++order) {
        int64_t chunk_id = chunk_scheduler.claimed_chunk_ids[order];
        const swbwa_chunk_debug_t *debug_chunk =
            &chunk_scheduler.chunk_debug[chunk_id];

        fprintf(stderr,
                "    %5" PRId64 " %7" PRId64 " %6d"
                "  [%12" PRId64 ", %12" PRId64 ")"
                " %12" PRId64 " %12" PRId64 " %11.6f%s\n",
                order, chunk_id, chunk_scheduler.global_tickets ? 0 :
                                (int)(chunk_id % mpi_size),
                debug_chunk->start, debug_chunk->end,
                debug_chunk->end - debug_chunk->start,
                debug_chunk->records,
                debug_chunk->stage2_seconds,
                debug_chunk->completed ? "" : "  incomplete");
    }
    fprintf(stderr,
            "==============================================================\n"
            "\n");
}

static void scheduler_debug_report(void)
{
    if (!chunk_scheduler.opened || !chunk_scheduler.debug_enabled) return;
    swbwa_mpi_print_rank_ordered(print_scheduler_debug_report_body);
}

void swbwa_mpi_fastq_scheduler_finish(void)
{
    double start;

    if (!chunk_scheduler.opened || chunk_scheduler.ticket_window == MPI_WIN_NULL) return;

    start = scheduler_debug_now();
    if (MPI_Barrier(MPI_COMM_WORLD) != MPI_SUCCESS)
        swbwa_mpi_abort("failed to drain FASTQ scheduler");
    if (chunk_scheduler.debug_enabled)
        chunk_scheduler.close_barrier_seconds +=
            scheduler_debug_now() - start;

    start = scheduler_debug_now();
    if (chunk_scheduler.online_index) {
        if (mpi_size > 1 &&
            (MPI_Win_unlock_all(chunk_scheduler.prefix_window) != MPI_SUCCESS ||
             MPI_Win_free(&chunk_scheduler.prefix_window) != MPI_SUCCESS))
            swbwa_mpi_abort("cannot release FASTQ prefix window");
        free(chunk_scheduler.prefix);
        chunk_scheduler.prefix = NULL;
        chunk_scheduler.online_index = 0;
    }
    if (MPI_Win_free(&chunk_scheduler.ticket_window) != MPI_SUCCESS)
        swbwa_mpi_abort("failed to release FASTQ ticket window");
    if (chunk_scheduler.debug_enabled)
        chunk_scheduler.close_win_free_seconds +=
            scheduler_debug_now() - start;

    if (chunk_scheduler.boundary_file != NULL) {
        fclose(chunk_scheduler.boundary_file);
        chunk_scheduler.boundary_file = NULL;
    }
    free(chunk_scheduler.chunk_boundaries);
    chunk_scheduler.chunk_boundaries = NULL;
    free(chunk_scheduler.record_offsets);
    chunk_scheduler.record_offsets = NULL;
}

void swbwa_mpi_fastq_scheduler_close(void)
{
    if (!chunk_scheduler.opened) return;
    swbwa_mpi_fastq_scheduler_finish();
    scheduler_debug_report();
    free(chunk_scheduler.claimed_chunk_ids);
    free(chunk_scheduler.chunk_debug);
    memset(&chunk_scheduler, 0, sizeof(chunk_scheduler));
}
#endif
