#include "codec_job.h"
#include "swbwa_host_workers.h"

void swbwa_codec_execute_mpe(swbwa_codec_job *job);

typedef struct {
    swbwa_codec_batch *batch;
    unsigned next;
} mpe_decode_task;

static void decode_jobs(void *opaque, int worker, int workers)
{
    mpe_decode_task *task = opaque;
    unsigned index;
    (void)worker;
    (void)workers;
    while ((index = __sync_fetch_and_add(&task->next, 1)) < task->batch->count)
        swbwa_codec_execute_mpe(&task->batch->jobs[index]);
}

int swbwa_codec_mpe_decode(swbwa_codec_batch *batch)
{
    mpe_decode_task task = {batch, 0};
    unsigned i;
    for (i = 0; i < batch->count; ++i)
        if (batch->jobs[i].operation != SWBWA_CODEC_DISCOVER &&
            batch->jobs[i].operation != SWBWA_CODEC_RESOLVE) return 0;
#if SWBWA_HOST_MPE_THREADS > 1
    /* The writer may briefly own the helpers. Make progress on Reader
     * instead of waiting for a whole alignment batch to release the CPEs.
     * A failed try_run has not touched next; only hand off the remainder. */
    while (task.next < batch->count && !swbwa_host_workers_try_run(decode_jobs, &task))
        swbwa_codec_execute_mpe(&batch->jobs[task.next++]);
    return 1;
#else
    return swbwa_host_workers_try_run(decode_jobs, &task);
#endif
}
