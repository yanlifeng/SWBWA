#include <slave.h>
#include <crts.h>
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "bwt.h"
#include "bwamem.h"
#include "swbwa_config.h"
#include "swbwa_cpe.h"
#include "swbwa_pe_batch.h"
#include "swbwa_cpe_profile.h"
#if SWBWA_ENABLE_CODEC
#include "../gzip/codec_job.h"
extern void swbwa_codec_worker(swbwa_codec_batch *batch);
#endif

#include "malloc_wrap.h"

/***********************************************************/
extern unsigned long swbwa_cpe_text_start;
extern unsigned long swbwa_cpe_text_size;
extern unsigned long swbwa_cpe_data_start;
extern unsigned long swbwa_cpe_data_size;
/***********************************************************/

__thread swbwa_cpe_task_t *swbwa_task;
#if SWBWA_ENABLE_CODEC && SWBWA_CPE_ALLOC_MODE == SWBWA_CPE_ALLOC_POOL
static __thread int swbwa_pool_ready;
#endif

static inline void swbwa_enter_cross_runtime(void)
{
    unsigned long csr_value;

    asm volatile("mov %0, $29\n\t"::"r"(swbwa_task->relocated_gp):);
    asm volatile("rcsr %0, 0xc4" : "=r"(csr_value));
    if (csr_value < 0x500000000000) {
        unsigned long relocated_csr =
            (unsigned long)swbwa_task->private_segment_copies +
            SWBWA_CPE_CSR_COPY_BYTES * _MYID + csr_value -
            SWBWA_CPE_PRIVATE_BASE;
        asm volatile("wcsr %0, 0xc4\n\t"::"r"(relocated_csr):);
    }
}

/* The CPE compiler uses address bit 45 for direct __uncached accesses.
 * MPE-supplied pointers do not inherit that alias; volatile is not enough. */
static inline void *swbwa_cross_uncached(const void *address)
{
    return (void *)((unsigned long)address | (1UL << 45));
}

/* The hardware PC is redirected here only once. Every task must return so
 * its stack frame is released before the MPE can publish the next task. */
void __attribute__((noreturn, noinline)) swbwa_cross_dispatch(void)
{
    swbwa_cross_command_t *command;
    volatile int *completion;
    unsigned long last_sequence = 0;
    int id;

    swbwa_enter_cross_runtime();
    command = swbwa_cross_uncached(swbwa_task->cross_command);
    id = _MYID;
    completion = swbwa_cross_uncached((const void *)(swbwa_task->completion_flags + id));
    for (;;) {
        unsigned long sequence = command->sequence;
        unsigned long stack_pointer;
        void (*entry)(void);

        if (sequence == last_sequence) continue;
        asm volatile("memb\n\t" ::: "memory");
        entry = (void (*)(void))command->entry;
        entry();
        asm volatile("mov $30, %0\n\t" : "=r"(stack_pointer));
        command->stack_pointer[id] = stack_pointer;
        last_sequence = sequence;
        /* Flush task writes before acknowledging, not after publication. */
        flush_slave_cache();
        asm volatile("memb\n\t" ::: "memory");
        *completion = 1;
        asm volatile("memb\n\t" ::: "memory");
    }
}

/*
 * Publish a fatal CPE condition to the polling MPE and park this core.
 * Keep error reporting independent of CPE stdio and its relocated runtime.
 */
void swbwa_cpe_fail(int code, long a, long b, long c)
{
    volatile long *slot = swbwa_task != NULL ? swbwa_task->error_info : NULL;

    if (slot == NULL) { /* no channel (standalone CPE run): best effort */
        printf("CPE %d fatal: code=%d a=%ld b=%ld c=%ld\n", _MYID, code, a, b, c);
        exit(EXIT_FAILURE);
    }
    /* Each CPE owns a separate slot; simultaneous failures cannot mix fields. */
    slot += _MYID * SWBWA_CPE_ERROR_WORDS;
    if (slot[0] == SWBWA_CPE_ERR_NONE) {
        slot[1] = _MYID;
        slot[2] = a;
        slot[3] = b;
        slot[4] = c;
        asm volatile("memb\n\t" ::: "memory");
        slot[0] = code;
        asm volatile("memb\n\t" ::: "memory");
    }
    flush_slave_cache();
    while (1) { }
}

/*
 * Route uClibc assertions through the same channel. The MPE validates string
 * addresses against the copied cross segment before dereferencing them.
 */
void __assert(const char *assertion, const char *file, int line,
              const char *function)
{
    (void)function;
    swbwa_cpe_fail(SWBWA_CPE_ERR_ASSERT, line, (long)(unsigned long)file,
                   (long)(unsigned long)assertion);
}

static void swbwa_cpe_publish_pool_usage(swbwa_cpe_task_t *task)
{
    task->pool_high_water[_MYID] = cpe_pool_high_water();
#if SWBWA_ENABLE_HOST_MALLOC_STATS
    swbwa_cpe_heap_snapshot(task->heap_live, task->heap_peak);
#endif
    task->ldm_outstanding[_MYID] = swbwa_ldm_outstanding();
    task->ldm_peak[_MYID] = swbwa_ldm_peak();
    task->ldm_refusals[_MYID] = swbwa_ldm_refusals();
#if SWBWA_CPE_LDM_ALLOC
    swbwa_ldm_allocator_stats(&task->ldm_alloc_stats[_MYID]);
#endif
}

static inline void swbwa_finish_standard_task(swbwa_cpe_task_t *task)
{
#if SWBWA_USE_MPI
#if SWBWA_USE_CGS
    athread_ssync_node();
#else
    athread_ssync_array();
#endif
    if (_MYID == 0) {
        asm volatile("memb\n\t" ::: "memory");
        task->completion_flags[0] = 1;
        flush_slave_cache();
    }
#else
    (void)task;
#endif
}

void state_init(swbwa_cpe_pool_params_t *para) {
    set_big_buffer(para->buffer, para->bytes_per_cpe);
#if SWBWA_ENABLE_CODEC && SWBWA_CPE_ALLOC_MODE == SWBWA_CPE_ALLOC_POOL
    swbwa_pool_ready = 1;
#endif
}

void pass_para(swbwa_cpe_task_t *ptr)
{
    swbwa_task = ptr;
}

void copy_priv_segment(swbwa_cpe_task_t *ptr) {
    void* my_priv_addr = ptr->private_segment_copies + SWBWA_CPE_CSR_COPY_BYTES * _MYID;
    memcpy(my_priv_addr, (void*)SWBWA_CPE_PRIVATE_BASE, SWBWA_CPE_CSR_COPY_BYTES);
}

void change_priv_segment(swbwa_cpe_task_t *ptr) {
    int tls_size = ptr->tls_relocation_count;
    unsigned long *tls_content = ptr->tls_relocations;
    void* my_priv_addr = ptr->private_segment_copies + SWBWA_CPE_CSR_COPY_BYTES * _MYID;
    int pre_instr_size = 8;
    for(unsigned long i = 0; i < (SWBWA_CPE_CSR_COPY_BYTES) / pre_instr_size; ++i) {
        unsigned long disp = i * pre_instr_size;
        unsigned long *addr = (unsigned long*)((unsigned long)my_priv_addr + disp);
        unsigned long content = *addr;
        if(content >= swbwa_cpe_text_start + swbwa_cpe_text_size) continue;
        if(content < swbwa_cpe_text_start) continue;

        /* Relocate CPE TLS references that point into the copied text. */
        for(int j = 0; j < tls_size; j++) {
            unsigned long content2 = *((unsigned long *)tls_content[j]);
            if(content == content2) {
                *addr = content + ptr->segment_offset;
                break;
            }
        }
    }
}

__uncached long work_counter;
int task_list[SWBWA_CPE_COUNT][SWBWA_MAX_TASKS_PER_CPE];
int task_num[SWBWA_CPE_COUNT];
long cur_id[SWBWA_CPE_COUNT];

void swbwa_cpe_fail_interval(long beg, long mid, long end, long l_pac,
                             unsigned long caller)
{
    if (swbwa_task && swbwa_task->error_info) {
        volatile long *slot = swbwa_task->error_info + _MYID * SWBWA_CPE_ERROR_WORDS;
        /* The replay pass walks a saved list instead of claiming new work. */
        slot[5] = swbwa_task->insert_samples && swbwa_task->pes
                ? -1 : cur_id[_MYID] * SWBWA_READS_PER_DYNAMIC_TASK;
        slot[6] = l_pac;
        slot[7] = (long)caller;
    }
    swbwa_cpe_fail(SWBWA_CPE_ERR_REF_INTERVAL, beg, mid, end);
}

static inline void reset_work_counter(void)
{
    if (_MYID != 0) return;
    work_counter = 0;
    asm volatile("memb\n\t" ::: "memory");
}

int acquire_task(int block_num) {
    asm volatile("faal %0, 0(%1)\n\t"
                 : "=r"(cur_id[_MYID])
                 : "r"(&work_counter)
                 : "memory");
    if (cur_id[_MYID] < block_num) {
        assert(task_num[_MYID] < SWBWA_MAX_TASKS_PER_CPE);
        task_list[_MYID][task_num[_MYID]++] = cur_id[_MYID];
    }
    return (int)cur_id[_MYID];
}

void worker1_s_pre_fast_cross(void) {
    swbwa_enter_cross_runtime();
    asm volatile("memb\n\t":::);
    swbwa_cpe_task_t *para = swbwa_task;

    reset_work_counter();
# if SWBWA_USE_CGS
    athread_ssync_node();
# else
    athread_ssync_array();
# endif
    task_num[_MYID] = 0;
    int block_num = ceil(1.0 * para->work_item_count / SWBWA_READS_PER_DYNAMIC_TASK);
    for(int i = acquire_task(block_num); i < block_num; i = acquire_task(block_num)) {
        int range_l = i * SWBWA_READS_PER_DYNAMIC_TASK;
        int range_r = range_l + SWBWA_READS_PER_DYNAMIC_TASK;
        if(range_r > para->work_item_count) range_r = para->work_item_count;
        for(int j = range_l; j < range_r; j++) {
            worker1_pre_fast(para->worker_data, j, _MYID, para->alignment_regions);
        }
    }

    return;
}

void worker1_s_fast_cross(void) {
    swbwa_enter_cross_runtime();
    swbwa_cpe_task_t *para = swbwa_task;

    for(long i = 0; i < task_num[_MYID]; i++) {
        int range_l = task_list[_MYID][i] * SWBWA_READS_PER_DYNAMIC_TASK;
        int range_r = range_l + SWBWA_READS_PER_DYNAMIC_TASK;
        if(range_r > para->work_item_count) range_r = para->work_item_count;
        for(int j = range_l; j < range_r; j++) {
            worker1_fast(para->worker_data, j, _MYID, para->alignment_regions);
        }
    }

    return;
}

void worker2_s_pre_fast_cross(void) {
    swbwa_enter_cross_runtime();
    swbwa_cpe_task_t *para = swbwa_task;

    reset_work_counter();
#if SWBWA_USE_CGS
    athread_ssync_node();
#else
    athread_ssync_array();
#endif
    task_num[_MYID] = 0;
    int block_num = ceil(1.0 * para->work_item_count / SWBWA_READS_PER_DYNAMIC_TASK);
    for(int i = acquire_task(block_num); i < block_num; i = acquire_task(block_num)) {
        int range_l = i * SWBWA_READS_PER_DYNAMIC_TASK;
        int range_r = range_l + SWBWA_READS_PER_DYNAMIC_TASK;
        if(range_r > para->work_item_count) range_r = para->work_item_count;
        for(int j = range_l; j < range_r; j++) {
            worker2_pre_fast(para->worker_data, j, _MYID, para->sam_lengths, para->sam_records);
        }
    }

    return;
}

void worker2_s_fast_cross(void) {
    swbwa_enter_cross_runtime();
    swbwa_cpe_task_t *para = swbwa_task;
 
    for(long i = 0; i < task_num[_MYID]; i++) {
        int range_l = task_list[_MYID][i] * SWBWA_READS_PER_DYNAMIC_TASK;
        int range_r = range_l + SWBWA_READS_PER_DYNAMIC_TASK;
        if(range_r > para->work_item_count) range_r = para->work_item_count;
        for(int j = range_l; j < range_r; j++) {
            worker2_fast(para->worker_data, j, _MYID, para->sam_lengths, para->sam_records);
        }
    }

    return;
}

static void skip_to_line_end(char *data_, long long *pos_, const long long size_) {
    while (*pos_ < size_ && data_[*pos_] != '\n') {
        ++(*pos_);
    }
}

static int64_t get_next_fastq(char *data_, long long pos_, const long long size_) {
    if(pos_ < 0) pos_ = 0;
    skip_to_line_end(data_, &pos_, size_);
    if (pos_ >= size_) return size_;
    ++pos_;

    while (pos_ < size_ && data_[pos_] != '@') {
        skip_to_line_end(data_, &pos_, size_);
        if (pos_ >= size_) return size_;
        ++pos_;
    }
    if (pos_ >= size_) return size_;
    int64_t pos0 = pos_;

    skip_to_line_end(data_, &pos_, size_);
    if (pos_ >= size_) return pos0;
    ++pos_;

    if (pos_ < size_ && data_[pos_] == '@')
        return pos_;
    skip_to_line_end(data_, &pos_, size_);
    if (pos_ >= size_) return pos0;
    ++pos_;
    assert(pos_ < size_ && data_[pos_] == '+');
    return pos0;
}

static int index_plain_partition(swbwa_cpe_task_t *params, long long begin, long long end)
{
    swbwa_fastq_partition_t *p = &params->index_out[_MYID];
    p->begin[0] = p->begin[1] = begin;
    p->end[0] = p->end[1] = end;
    p->plain = 1;
    p->records = count_fastq_records(params->fastq_buffer[0] + begin, end - begin);
    return (int)p->records;
}

static int format_fastq_partition(swbwa_cpe_task_t *params)
{
    long long input_chunk_size;
    long long input_begin;
    long long input_end;
    long long output_chunk_size;
    long long output_begin;
    long long output_end;
    int is_paired = params->fastq_size[1] > 0;
    int64_t *bases = params->pe_base_counts ? params->pe_base_counts + _MYID : NULL;
    if (params->pe_input)
        return swbwa_pe_gather(params->pe_input, params->pe_destination,
                               params->work_item_count, _MYID, SWBWA_CPE_COUNT);

    if (params->fastq_partitions != NULL) {
        const swbwa_fastq_partition_t part = params->fastq_partitions[_MYID];
        output_chunk_size = params->formatted_buffer_size / SWBWA_CPE_COUNT;
        output_begin = _MYID * output_chunk_size;
        return format_seqs(params->fastq_buffer[0] + part.begin[0],
                           part.end[0] - part.begin[0],
                           is_paired ? params->fastq_buffer[1] + part.begin[1] : NULL,
                           is_paired ? part.end[1] - part.begin[1] : 0,
                           params->formatted_buffer[0] + output_begin,
                           is_paired ? params->formatted_buffer[1] + output_begin : NULL,
                           output_chunk_size, params->worker_data, &part, NULL);
    }

    if (params->fastq_size[0] < SWBWA_CPE_COUNT * (1 << 10)) {
        if (params->index_out)
            return index_plain_partition(params, _MYID ? params->fastq_size[0] : 0,
                                         params->fastq_size[0]);
        if (_MYID == 0) {
            return format_seqs(params->fastq_buffer[0], params->fastq_size[0],
                               params->fastq_buffer[1], params->fastq_size[1],
                               params->formatted_buffer[0], params->formatted_buffer[1],
                               params->formatted_buffer_size, params->worker_data, NULL, bases);
        }
        return format_seqs(NULL, 0, NULL, 0, NULL, NULL, 0,
                           params->worker_data, NULL, bases);
    }

    input_chunk_size = (params->fastq_size[0] + SWBWA_CPE_COUNT - 1) /
                       SWBWA_CPE_COUNT;
    input_begin = _MYID * input_chunk_size;
    input_end = input_begin + input_chunk_size;
    if (input_end > params->fastq_size[0]) input_end = params->fastq_size[0];

    if (_MYID > 0)
        input_begin = get_next_fastq(params->fastq_buffer[0],
                                     input_begin - (1 << 10),
                                     params->fastq_size[0]);
    if (_MYID < SWBWA_CPE_COUNT - 1)
        input_end = get_next_fastq(params->fastq_buffer[0],
                                   input_end - (1 << 10),
                                   params->fastq_size[0]);

    if (params->index_out)
        return index_plain_partition(params, input_begin, input_end);

    output_chunk_size = (params->formatted_buffer_size + SWBWA_CPE_COUNT - 1) /
                        SWBWA_CPE_COUNT;
    output_begin = _MYID * output_chunk_size;
    output_end = output_begin + output_chunk_size;
    if (output_end > params->formatted_buffer_size)
        output_end = params->formatted_buffer_size;
    if (bases) {
        /* A formatted record is shorter than its raw span. Separate adjacent
         * writers even when their input boundary is not word-aligned. */
        output_begin = ((input_begin + 63) & ~63LL) + 64LL * _MYID;
        output_end = output_begin + (input_end - input_begin);
        assert(output_end <= params->formatted_buffer_size);
    }

    return format_seqs(params->fastq_buffer[0] + input_begin,
                       input_end - input_begin,
                       is_paired ? params->fastq_buffer[1] + input_begin : NULL,
                       is_paired ? input_end - input_begin : 0,
                       params->formatted_buffer[0] + output_begin,
                       is_paired ? params->formatted_buffer[1] + output_begin : NULL,
                       output_end - output_begin, params->worker_data, NULL, bases);
}

void cpe_format_pre_cross(void)
{
    swbwa_enter_cross_runtime();
    swbwa_task->formatted_read_counts[_MYID] =
        format_fastq_partition(swbwa_task);
    return;
}

#if SWBWA_ENABLE_CODEC
void swbwa_codec(swbwa_cpe_task_t *para)
{
    /* Share the runtime with alignment without resetting its live SAM state. */
    swbwa_codec_worker((swbwa_codec_batch *)para->codec_batch);
    swbwa_finish_standard_task(para);
}

void swbwa_codec_cross(void)
{
    swbwa_enter_cross_runtime();
#if SWBWA_CPE_ALLOC_MODE == SWBWA_CPE_ALLOC_POOL
    if (!swbwa_pool_ready)
        swbwa_cpe_fail(SWBWA_CPE_ERR_POOL_BAD_POOL, 0, 0, 0);
#endif
    /* Decoder temporaries must die on their owning CPE before this returns.
     * Do not begin/reset the alignment LDM arena or touch its task_list. */
    swbwa_codec_worker((swbwa_codec_batch *)swbwa_task->codec_batch);
}
#endif

static void process_alignment_tasks(swbwa_cpe_task_t *para)
{
    /* The second PE pass must return to the CPE owning each private vector.
     * Keep this list intact for the subsequent SAM copy as well. */
    if (para->insert_samples && para->pes) {
#if SWBWA_CPE_LDM_ALLOC >= 3
        swbwa_ldm_allocator_resume();
#endif
        for (int t = 0; t < task_num[_MYID]; ++t) {
            int begin = task_list[_MYID][t] * SWBWA_READS_PER_DYNAMIC_TASK;
            int end = begin + SWBWA_READS_PER_DYNAMIC_TASK;
            if (end > para->work_item_count) end = para->work_item_count;
            worker12_finish_pe(para->worker_data, begin, end, para->sam_lengths,
                               para->sam_records, para->pes);
        }
#if SWBWA_CPE_LDM_ALLOC >= 3
        swbwa_ldm_allocator_suspend();
#endif
        return;
    }
    void *worker_context = worker12_context_init(para->worker_data);
    reset_work_counter();
#if SWBWA_USE_CGS
    athread_ssync_node();
#else
    athread_ssync_array();
#endif
    task_num[_MYID] = 0;
    int block_num = ceil(1.0 * para->work_item_count / SWBWA_READS_PER_DYNAMIC_TASK);
    for(int i = acquire_task(block_num); i < block_num; i = acquire_task(block_num)) {
        int l_pos = i * SWBWA_READS_PER_DYNAMIC_TASK;
        int r_pos = l_pos + SWBWA_READS_PER_DYNAMIC_TASK;
        if(r_pos > para->work_item_count) r_pos = para->work_item_count;
		worker12_pre_fast(para->worker_data, worker_context, l_pos, r_pos,
		                  _MYID, para->sam_lengths, para->sam_records,
		                  para->pes, para->insert_samples);
    }
	worker12_context_destroy(worker_context);
}

void worker12_s_pre_fast_cross(void) {
    swbwa_enter_cross_runtime();
    swbwa_cpe_task_t *para = swbwa_task;
#if SWBWA_LDM_UNIFIED
    swbwa_ldm_set_policy(&para->ldm_policy);
#endif

	swbwa_cpe_profile_enter(para->profile_counters);
	swbwa_matesw_profile_reset();
	swbwa_cpe_profile_start(SWBWA_CPE_PROFILE_WORKER_ALIGNMENT);
    process_alignment_tasks(para);
	swbwa_matesw_profile_commit(
		para->matesw_profile == NULL ? NULL : &para->matesw_profile[_MYID]);

    swbwa_cpe_profile_stop(SWBWA_CPE_PROFILE_WORKER_ALIGNMENT);
    swbwa_cpe_profile_exit(para->profile_counters);
#if SWBWA_ENABLE_HOST_MALLOC_STATS
    swbwa_cpe_heap_snapshot(para->heap_live, para->heap_peak);
#endif
    return;
}

static void copy_sam_tasks(swbwa_cpe_task_t *para)
{
    /* Packed neighbours may share a partially written word at either edge.
     * Alternate task parity, retaining the CPE that owns each allocation. */
    const int passes = worker12_packed_sam(para->worker_data) ? 2 : 1;
    for (int phase = 0; phase < passes; ++phase) {
        if (phase) {
            flush_slave_cache();
            asm volatile("memb" ::: "memory");
#if SWBWA_USE_CGS
            athread_ssync_node();
#else
            athread_ssync_array();
#endif
        }
        for (long i = 0; i < task_num[_MYID]; ++i) {
            int task = task_list[_MYID][i];
            if (passes == 2 && (task & 1) != phase) continue;
            int begin = task * SWBWA_READS_PER_DYNAMIC_TASK;
            int end = begin + SWBWA_READS_PER_DYNAMIC_TASK;
            if (end > para->work_item_count) end = para->work_item_count;
            worker12_fast(para->worker_data, begin, end, _MYID, para->sam_lengths,
                          para->sam_records, para->sequence_ids);
        }
    }
}

void worker12_s_fast_cross(void) {
    swbwa_enter_cross_runtime();
    swbwa_cpe_task_t *para = swbwa_task;
#if SWBWA_CPE_LDM_ALLOC >= 3
    swbwa_ldm_allocator_resume();
#endif
    swbwa_cpe_profile_enter(para->profile_counters);
    swbwa_cpe_profile_start(SWBWA_CPE_PROFILE_SAM_COPY);
    copy_sam_tasks(para);

    swbwa_cpe_profile_stop(SWBWA_CPE_PROFILE_SAM_COPY);
    swbwa_cpe_profile_exit(para->profile_counters);
#if SWBWA_CPE_LDM_ALLOC >= 3
    swbwa_ldm_allocator_end();
#endif
    swbwa_cpe_publish_pool_usage(para);
    return;
}

void worker1_s_pre_fast(swbwa_cpe_task_t *para) {
 
# if SWBWA_USE_CGS
    reset_work_counter();
    athread_ssync_node();
# else
    reset_work_counter();
    athread_ssync_array();
# endif
    task_num[_MYID] = 0;
    int block_num = ceil(1.0 * para->work_item_count / SWBWA_READS_PER_DYNAMIC_TASK);
    for(int i = acquire_task(block_num); i < block_num; i = acquire_task(block_num)) {
        int range_l = i * SWBWA_READS_PER_DYNAMIC_TASK;
        int range_r = range_l + SWBWA_READS_PER_DYNAMIC_TASK;
        if(range_r > para->work_item_count) range_r = para->work_item_count;
        for(int j = range_l; j < range_r; j++) {
            worker1_pre_fast(para->worker_data, j, _MYID, para->alignment_regions);
        }
    }
}

void worker1_s_fast(swbwa_cpe_task_t *para) {
    for(long i = 0; i < task_num[_MYID]; i++) {
        int range_l = task_list[_MYID][i] * SWBWA_READS_PER_DYNAMIC_TASK;
        int range_r = range_l + SWBWA_READS_PER_DYNAMIC_TASK;
        if(range_r > para->work_item_count) range_r = para->work_item_count;
        for(int j = range_l; j < range_r; j++) {
            worker1_fast(para->worker_data, j, _MYID, para->alignment_regions);
        }
    }

}

void worker2_s_pre_fast(swbwa_cpe_task_t *para) {
    reset_work_counter();
#if SWBWA_USE_CGS
    athread_ssync_node();
#else
    athread_ssync_array();
#endif
    task_num[_MYID] = 0;
    int block_num = ceil(1.0 * para->work_item_count / SWBWA_READS_PER_DYNAMIC_TASK);
    for(int i = acquire_task(block_num); i < block_num; i = acquire_task(block_num)) {
        int range_l = i * SWBWA_READS_PER_DYNAMIC_TASK;
        int range_r = range_l + SWBWA_READS_PER_DYNAMIC_TASK;
        if(range_r > para->work_item_count) range_r = para->work_item_count;
        for(int j = range_l; j < range_r; j++) {
            worker2_pre_fast(para->worker_data, j, _MYID, para->sam_lengths, para->sam_records);
        }
    }

}

void worker2_s_fast(swbwa_cpe_task_t *para) {
    for(long i = 0; i < task_num[_MYID]; i++) {
        int range_l = task_list[_MYID][i] * SWBWA_READS_PER_DYNAMIC_TASK;
        int range_r = range_l + SWBWA_READS_PER_DYNAMIC_TASK;
        if(range_r > para->work_item_count) range_r = para->work_item_count;
        for(int j = range_l; j < range_r; j++) {
            worker2_fast(para->worker_data, j, _MYID, para->sam_lengths, para->sam_records);
        }
    }

}

void cpe_format_pre(swbwa_cpe_task_t *para)
{
    para->formatted_read_counts[_MYID] =
        format_fastq_partition(para);
    swbwa_finish_standard_task(para);
}

void worker12_s_pre_fast(swbwa_cpe_task_t *para) {
#if SWBWA_USE_MPI
    swbwa_task = para;
#endif
	swbwa_cpe_profile_enter(para->profile_counters);
	swbwa_matesw_profile_reset();
	swbwa_cpe_profile_start(SWBWA_CPE_PROFILE_WORKER_ALIGNMENT);
    process_alignment_tasks(para);
	swbwa_matesw_profile_commit(
		para->matesw_profile == NULL ? NULL : &para->matesw_profile[_MYID]);
    swbwa_cpe_profile_stop(SWBWA_CPE_PROFILE_WORKER_ALIGNMENT);
    swbwa_cpe_profile_exit(para->profile_counters);
#if SWBWA_ENABLE_HOST_MALLOC_STATS
    swbwa_cpe_heap_snapshot(para->heap_live, para->heap_peak);
#endif
#if SWBWA_USE_MPI
    swbwa_task = NULL;
#endif
    swbwa_finish_standard_task(para);
}

void worker12_s_fast(swbwa_cpe_task_t *para) {
    swbwa_cpe_profile_enter(para->profile_counters);
    swbwa_cpe_profile_start(SWBWA_CPE_PROFILE_SAM_COPY);
    copy_sam_tasks(para);
    swbwa_cpe_profile_stop(SWBWA_CPE_PROFILE_SAM_COPY);
    swbwa_cpe_profile_exit(para->profile_counters);
    swbwa_cpe_publish_pool_usage(para);
    swbwa_finish_standard_task(para);
}
