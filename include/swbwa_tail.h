#ifndef SWBWA_TAIL_H
#define SWBWA_TAIL_H

#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <errno.h>

#define SWBWA_TAIL_AUTO (-1)
#ifndef SWBWA_MPI_DEFAULT_TAIL_PERCENT
#define SWBWA_MPI_DEFAULT_TAIL_PERCENT SWBWA_TAIL_AUTO
#endif
#if SWBWA_MPI_DEFAULT_TAIL_PERCENT < -1 || SWBWA_MPI_DEFAULT_TAIL_PERCENT > 100
#error "Invalid MPI tail policy"
#endif

static inline int swbwa_tail_setting(void)
{
    const char *value = getenv("SWBWA_MPI_TAIL_PERCENT");
    char *end;
    long percent;
    if (!value || !*value) return SWBWA_MPI_DEFAULT_TAIL_PERCENT;
    if (strcmp(value, "auto") == 0) return SWBWA_TAIL_AUTO;
    errno = 0;
    percent = strtol(value, &end, 10);
    return errno || *end || percent < 0 || percent > 100 ? -2 : (int)percent;
}

typedef struct {
    uint64_t body, width, count;
} swbwa_tail_plan_t;

/* Units are R1 bytes or complete records. Keep the bulk CPE batch size;
 * split at most one rank wave, capped at the last tenth (rounded up).
 * A streaming decoder must never renumber a published chunk. */
static inline swbwa_tail_plan_t swbwa_rank_tail(uint64_t total, uint64_t width,
                                               int ranks, uint64_t published)
{
    const uint64_t n = total / width + (total % width != 0);
    swbwa_tail_plan_t plan = {n, width, n};
    if (ranks <= 1 || published >= n || width < 2) return plan;
    uint64_t wave = n / 10 + (n % 10 != 0);
    if (wave > (uint64_t)ranks) wave = (uint64_t)ranks;
    if (wave > n - published) wave = n - published;
    const uint64_t body = n - wave;
    const uint64_t half = width / 2 + width % 2;
    const uint64_t remaining = total - body * width;
    const uint64_t pieces = remaining / half + (remaining % half != 0);
    if (pieces > wave) {
        plan.body = body;
        plan.width = half;
        plan.count = body + pieces;
    }
    return plan;
}

#endif
