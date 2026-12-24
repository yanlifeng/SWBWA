#ifndef SWBWA_CONFIG_H
#define SWBWA_CONFIG_H

/* Fail old experiment commands instead of silently running a different mode. */
#if defined(SWBWA_CPE_POOL_INDEX) || defined(SWBWA_CPE_POOL_INDEX_CAPACITY) || \
    defined(SWBWA_CPE_TASK_LEASE) || defined(SWBWA_CPE_TASK_QUEUES) || \
    defined(SWBWA_CROSS_FINISH_BARRIER) || defined(SWBWA_CROSS_POLL_BACKOFF) || \
    defined(SWBWA_ENABLE_PACKED_INT8)
#error "retired CPE experiment option; remove it from EXTRA_CPPFLAGS"
#endif

/*
 * Central build-time configuration shared by MPE and CPE code.
 *
 * Prefer the Makefile interface instead of defining these values directly:
 *
 *   make EXEC_MODE=single CPE_ALLOCATOR=system
 *   make EXEC_MODE=cgs CPE_ALLOCATOR=system
 *   make EXEC_MODE=cgs_cross CPE_ALLOCATOR=pool
 *   make USE_MPI=1 MPI_INPUT_MODE=dynamic OUTPUT_MODE=split
 *   make USE_MPI=1 MPI_INPUT_MODE=dynamic MPI_EXACT_READ_INDEX=1
 *   make HOST_MALLOC_WRAPPER=1 HOST_MALLOC_STATS=1
 *   make CPE_PROFILE=1 CPE_PROFILE_CG=5
 *   make KSW_U8_MODE=float16_32
 */

#ifndef SWBWA_USE_MPI
#define SWBWA_USE_MPI 0
#endif
#ifndef SWBWA_ENABLE_HADA
#define SWBWA_ENABLE_HADA 0
#endif

/* The Makefile enables the optional C++ gzip reader in production builds. */
#ifndef SWBWA_ENABLE_GZIP_INPUT
#define SWBWA_ENABLE_GZIP_INPUT 0
#endif

#ifndef SWBWA_ENABLE_GZIP_OUTPUT
#define SWBWA_ENABLE_GZIP_OUTPUT 0
#endif
#define SWBWA_ENABLE_CODEC (SWBWA_ENABLE_GZIP_INPUT || SWBWA_ENABLE_GZIP_OUTPUT)

#if SWBWA_USE_MPI != 0 && SWBWA_USE_MPI != 1
#error "SWBWA_USE_MPI must be 0 or 1"
#endif

#ifndef SWBWA_ENABLE_CPE_KERNEL_OPT
#define SWBWA_ENABLE_CPE_KERNEL_OPT 1
#endif

#if SWBWA_ENABLE_CPE_KERNEL_OPT != 0 && SWBWA_ENABLE_CPE_KERNEL_OPT != 1
#error "SWBWA_ENABLE_CPE_KERNEL_OPT must be 0 or 1"
#endif

#define SWBWA_MPI_INPUT_STATIC  1
#define SWBWA_MPI_INPUT_DYNAMIC 2

#if SWBWA_USE_MPI
#ifndef SWBWA_MPI_INPUT_MODE
#define SWBWA_MPI_INPUT_MODE SWBWA_MPI_INPUT_DYNAMIC
#endif

#if SWBWA_MPI_INPUT_MODE != SWBWA_MPI_INPUT_STATIC && \
    SWBWA_MPI_INPUT_MODE != SWBWA_MPI_INPUT_DYNAMIC
#error "invalid SWBWA_MPI_INPUT_MODE"
#endif

#ifndef SWBWA_MPI_EXACT_READ_INDEX
#define SWBWA_MPI_EXACT_READ_INDEX 1
#endif

#if SWBWA_MPI_EXACT_READ_INDEX != 0 && SWBWA_MPI_EXACT_READ_INDEX != 1
#error "SWBWA_MPI_EXACT_READ_INDEX must be 0 or 1"
#endif
#endif /* SWBWA_USE_MPI */

#define SWBWA_OUTPUT_SPLIT             1
#define SWBWA_OUTPUT_SINGLE_UNORDERED  2
#define SWBWA_OUTPUT_DISCARD           3
#define SWBWA_OUTPUT_SINGLE_ORDERED    4
#define SWBWA_OUTPUT_SINGLE_FILE \
    (SWBWA_OUTPUT_MODE == SWBWA_OUTPUT_SINGLE_UNORDERED || \
     SWBWA_OUTPUT_MODE == SWBWA_OUTPUT_SINGLE_ORDERED)

#ifndef SWBWA_OUTPUT_MODE
#define SWBWA_OUTPUT_MODE SWBWA_OUTPUT_SPLIT
#endif

#if SWBWA_OUTPUT_MODE != SWBWA_OUTPUT_SPLIT && \
    SWBWA_OUTPUT_MODE != SWBWA_OUTPUT_SINGLE_UNORDERED && \
    SWBWA_OUTPUT_MODE != SWBWA_OUTPUT_DISCARD && \
    SWBWA_OUTPUT_MODE != SWBWA_OUTPUT_SINGLE_ORDERED
#error "invalid SWBWA_OUTPUT_MODE"
#endif

#if !SWBWA_USE_MPI && SWBWA_OUTPUT_SINGLE_FILE
#error "single-file MPI output requires SWBWA_USE_MPI=1"
#endif
#if SWBWA_OUTPUT_MODE == SWBWA_OUTPUT_SINGLE_ORDERED && \
    SWBWA_MPI_INPUT_MODE != SWBWA_MPI_INPUT_DYNAMIC && !SWBWA_ENABLE_GZIP_INPUT
#error "single_ordered requires dynamic FASTQ input or online gzip input"
#endif

/* Profiling only: reserve full output extents, but do not create/write a SAM. */
#ifndef SWBWA_OUTPUT_RMA_ONLY
#define SWBWA_OUTPUT_RMA_ONLY 0
#endif
#if SWBWA_OUTPUT_RMA_ONLY != 0 && SWBWA_OUTPUT_RMA_ONLY != 1
#error "SWBWA_OUTPUT_RMA_ONLY must be 0 or 1"
#endif
#if SWBWA_OUTPUT_RMA_ONLY && (!SWBWA_USE_MPI || \
    !SWBWA_OUTPUT_SINGLE_FILE)
#error "SWBWA_OUTPUT_RMA_ONLY requires MPI single-file output"
#endif

#ifndef SWBWA_OUTPUT_HASH_SINK
#define SWBWA_OUTPUT_HASH_SINK 0
#endif
#if SWBWA_OUTPUT_HASH_SINK != 0 && SWBWA_OUTPUT_HASH_SINK != 1
#error "SWBWA_OUTPUT_HASH_SINK must be 0 or 1"
#endif
#if SWBWA_OUTPUT_HASH_SINK && (SWBWA_OUTPUT_RMA_ONLY || SWBWA_OUTPUT_MODE == SWBWA_OUTPUT_DISCARD || SWBWA_CPE_DISCARD_DIGEST)
#error "Hash output requires the normal SAM packing and write path"
#endif

/* Zero hashes each complete SAM blob; a positive limit is profiling only. */
#ifndef SWBWA_DISCARD_HASH_BYTES
#define SWBWA_DISCARD_HASH_BYTES 0
#endif
#if SWBWA_DISCARD_HASH_BYTES < 0
#error "SWBWA_DISCARD_HASH_BYTES must be non-negative"
#endif

#define SWBWA_EXEC_SINGLE_CG  1
#define SWBWA_EXEC_CGS        2
#define SWBWA_EXEC_CGS_CROSS  3

#ifndef SWBWA_EXEC_MODE
#define SWBWA_EXEC_MODE SWBWA_EXEC_CGS_CROSS
#endif

#if SWBWA_EXEC_MODE != SWBWA_EXEC_SINGLE_CG && \
    SWBWA_EXEC_MODE != SWBWA_EXEC_CGS && \
    SWBWA_EXEC_MODE != SWBWA_EXEC_CGS_CROSS
#error "invalid SWBWA_EXEC_MODE"
#endif

#if SWBWA_EXEC_MODE == SWBWA_EXEC_SINGLE_CG
#define SWBWA_USE_CGS 0
#define SWBWA_CPE_COUNT 64
#define SWBWA_CG_COUNT 1
#else
#define SWBWA_USE_CGS 1
#define SWBWA_CPE_COUNT 384
#define SWBWA_CG_COUNT 6
#endif

#if SWBWA_EXEC_MODE == SWBWA_EXEC_CGS_CROSS
#define SWBWA_USE_CROSS_SEGMENT 1
#else
#define SWBWA_USE_CROSS_SEGMENT 0
#endif

#define SWBWA_CPE_ALLOC_SYSTEM 1
#define SWBWA_CPE_ALLOC_POOL   2

#ifndef SWBWA_CPE_ALLOC_MODE
#define SWBWA_CPE_ALLOC_MODE SWBWA_CPE_ALLOC_SYSTEM
#endif

#if SWBWA_CPE_ALLOC_MODE != SWBWA_CPE_ALLOC_SYSTEM && \
    SWBWA_CPE_ALLOC_MODE != SWBWA_CPE_ALLOC_POOL
#error "invalid SWBWA_CPE_ALLOC_MODE"
#endif

/* Native BigShare uses one MPE unless helpers are explicitly requested. */
#ifndef SWBWA_HOST_MPE_THREADS
#if SWBWA_EXEC_MODE == SWBWA_EXEC_CGS && SWBWA_CPE_ALLOC_MODE == SWBWA_CPE_ALLOC_SYSTEM
#define SWBWA_HOST_MPE_THREADS 1
#else
#define SWBWA_HOST_MPE_THREADS SWBWA_CG_COUNT
#endif
#endif
#if SWBWA_HOST_MPE_THREADS != 1 && SWBWA_HOST_MPE_THREADS != 6
#error "SWBWA_HOST_MPE_THREADS must be 1 or 6"
#endif
#if SWBWA_HOST_MPE_THREADS > SWBWA_CG_COUNT
#error "SWBWA_HOST_MPE_THREADS=6 requires full-chip cgs/cgs_cross execution"
#endif

#ifndef SWBWA_ENABLE_HOST_MALLOC_WRAPPER
#define SWBWA_ENABLE_HOST_MALLOC_WRAPPER 1
#endif

#ifndef SWBWA_ENABLE_HOST_MALLOC_STATS
#define SWBWA_ENABLE_HOST_MALLOC_STATS 0
#endif

#if SWBWA_ENABLE_HOST_MALLOC_STATS != 0 && \
    SWBWA_ENABLE_HOST_MALLOC_STATS != 1
#error "SWBWA_ENABLE_HOST_MALLOC_STATS must be 0 or 1"
#endif

#if SWBWA_ENABLE_HOST_MALLOC_STATS && !SWBWA_ENABLE_HOST_MALLOC_WRAPPER
#error "host malloc statistics require the host malloc wrapper"
#endif

#ifndef SWBWA_ENABLE_CPE_PROFILE
#define SWBWA_ENABLE_CPE_PROFILE 0
#endif

#if SWBWA_ENABLE_CPE_PROFILE != 0 && SWBWA_ENABLE_CPE_PROFILE != 1
#error "SWBWA_ENABLE_CPE_PROFILE must be 0 or 1"
#endif

#ifndef SWBWA_CPE_PROFILE_CG
#define SWBWA_CPE_PROFILE_CG 0
#endif

#if SWBWA_CPE_PROFILE_CG < 0 || SWBWA_CPE_PROFILE_CG >= 6
#error "SWBWA_CPE_PROFILE_CG must be between 0 and 5"
#endif

#ifndef SWBWA_ENABLE_CPE_MALLOC_WRAPPER
#if SWBWA_CPE_ALLOC_MODE == SWBWA_CPE_ALLOC_POOL || SWBWA_ENABLE_HOST_MALLOC_STATS
#define SWBWA_ENABLE_CPE_MALLOC_WRAPPER 1
#else
#define SWBWA_ENABLE_CPE_MALLOC_WRAPPER 0
#endif
#endif

#include "swbwa_ldm_config.h"

#define SWBWA_KSW_U8_INT32_16   1
#define SWBWA_KSW_U8_FLOAT16_16 2
#define SWBWA_KSW_U8_FLOAT16_32 3

#define SWBWA_KSW_I16_SCALAR_8 1
#define SWBWA_KSW_I16_INT32_8  2

#ifndef SWBWA_KSW_U8_MODE
#define SWBWA_KSW_U8_MODE SWBWA_KSW_U8_INT32_16
#endif

#ifndef SWBWA_KSW_I16_MODE
#define SWBWA_KSW_I16_MODE SWBWA_KSW_I16_INT32_8
#endif

#ifndef SWBWA_ENABLE_MATESW_DUAL_FORWARD
#define SWBWA_ENABLE_MATESW_DUAL_FORWARD 1
#endif

#if SWBWA_KSW_U8_MODE != SWBWA_KSW_U8_INT32_16 && \
    SWBWA_KSW_U8_MODE != SWBWA_KSW_U8_FLOAT16_16 && \
    SWBWA_KSW_U8_MODE != SWBWA_KSW_U8_FLOAT16_32
#error "invalid SWBWA_KSW_U8_MODE"
#endif

#if SWBWA_KSW_I16_MODE != SWBWA_KSW_I16_SCALAR_8 && \
    SWBWA_KSW_I16_MODE != SWBWA_KSW_I16_INT32_8
#error "invalid SWBWA_KSW_I16_MODE"
#endif

#if SWBWA_KSW_U8_MODE == SWBWA_KSW_U8_INT32_16
#define SWBWA_ENABLE_FLOAT16_VECTOR 0
#define SWBWA_KSW_U8_LOGICAL_LANES  16
#elif SWBWA_KSW_U8_MODE == SWBWA_KSW_U8_FLOAT16_16
#define SWBWA_ENABLE_FLOAT16_VECTOR 1
#define SWBWA_KSW_U8_LOGICAL_LANES  16
#else
/* Experimental: faster on some inputs, but not SAM-equivalent. */
#define SWBWA_ENABLE_FLOAT16_VECTOR 1
#define SWBWA_KSW_U8_LOGICAL_LANES  32
#endif

/* CPE tasks use one shared atomic counter, with one read/pair per ticket. */
#define SWBWA_READS_PER_DYNAMIC_TASK    1
#define SWBWA_MAX_TASKS_PER_CPE          (50 << 10)
#define SWBWA_PIPELINE_QUEUE_CAPACITY    4
#define SWBWA_PIPELINE_BUFFER_COUNT      (SWBWA_PIPELINE_QUEUE_CAPACITY + 1)

/* Match the legacy target of 1024 reads/CPE at 300 estimated bytes/read. */
#ifndef SWBWA_DEFAULT_FASTQ_BYTES_PER_CG
#define SWBWA_DEFAULT_FASTQ_BYTES_PER_CG (64LL * 1024 * 300)
#endif

/* Only the reader prefetch queue grows; the SAM ring still bounds the writer. */
#define SWBWA_PIPELINE_INPUT_QUEUE_CAPACITY 8

#ifdef SWBWA_CPE_POOL_BYTES_PER_CPE
/* An explicit build-time budget still overrides both runtime choices. */
#define SWBWA_CPE_POOL_FIXED_BYTES SWBWA_CPE_POOL_BYTES_PER_CPE
#else
/* Without -I, PE inference retains candidates until the second CPE pass. */
#define SWBWA_CPE_POOL_BYTES_PER_CPE (24LL << 20)
#define SWBWA_CPE_POOL_FIXED_BYTES (12LL << 20)
#endif

#ifndef SWBWA_CPE_FORMAT_BUFFER_BYTES
#define SWBWA_CPE_FORMAT_BUFFER_BYTES (512LL << 20)
#endif

#ifndef SWBWA_OUTPUT_BUFFER_BYTES
#define SWBWA_OUTPUT_BUFFER_BYTES (64LL << 20)
#endif

#define SWBWA_SAM_RECORD_SLACK_BYTES 10
#define SWBWA_MAX_READS_PER_BATCH    2000000

#define SWBWA_CPE_POOL_TOTAL_BYTES \
    (1LL * SWBWA_CPE_COUNT * SWBWA_CPE_POOL_BYTES_PER_CPE)

/*
 * Cross dispatch and native MPI alignment report failures to the MPE.
 * Kernels without a polling owner keep the CPE stdio/exit fallback.
 */
enum {
    SWBWA_CPE_ERR_NONE = 0,
    SWBWA_CPE_ERR_POOL_EXHAUSTED,
    SWBWA_CPE_ERR_POOL_TREE_LIMIT,
    SWBWA_CPE_ERR_POOL_SIZE_OVERFLOW,
    SWBWA_CPE_ERR_POOL_BAD_POOL,
    SWBWA_CPE_ERR_POOL_DOUBLE_FREE,
    SWBWA_CPE_ERR_ALLOC_FAILED,
    SWBWA_CPE_ERR_FORMAT_TOO_MANY_READS,
    SWBWA_CPE_ERR_FORMAT_BUFFER_FULL,
    SWBWA_CPE_ERR_FASTQ_TRUNCATED,
    SWBWA_CPE_ERR_FASTQ_COUNT_MISMATCH,
    SWBWA_CPE_ERR_FASTQ_PAIR_SHORT,
    SWBWA_CPE_ERR_ASSERT,
    SWBWA_CPE_ERR_FETCH_SEQ,
    SWBWA_CPE_ERR_LDM_EXHAUSTED,
    SWBWA_CPE_ERR_LDM_ALLOC_STATE,
    SWBWA_CPE_ERR_REF_INTERVAL
};

/* code, CPE id, three values, and optional failure-specific context. */
#define SWBWA_CPE_ERROR_WORDS 8 /* One cache-line-sized slot per CPE. */

#ifdef __cplusplus
extern "C" {
#endif
void swbwa_cpe_fail(int code, long a, long b, long c) __attribute__((noreturn));
void swbwa_cpe_fail_interval(long beg, long mid, long end, long l_pac,
                             unsigned long caller) __attribute__((noreturn));
long cpe_pool_high_water(void);

/* Accounted wrappers around the SDK LDM allocator, so a leak or a failed
 * request is reported with numbers instead of a NULL-pointer assertion. */
void *swbwa_ldm_alloc(unsigned long bytes, int site);
void swbwa_ldm_release(void *ptr, unsigned long bytes);
void swbwa_ldm_begin_batch(void);
long swbwa_ldm_outstanding(void);
long swbwa_ldm_peak(void);
long swbwa_ldm_refusals(void);
#ifdef __cplusplus
}
#endif

#endif /* SWBWA_CONFIG_H */
