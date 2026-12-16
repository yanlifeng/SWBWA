#ifndef SWBWA_PE_BATCH_H
#define SWBWA_PE_BATCH_H

#include <string.h>
#include "swbwa_config.h"

/* Include after bwa.h. The processor owns each formatted physical block
 * until its final logical batch has finished producing SAM. All indices
 * refer to pairs, not individual reads. */
typedef struct swbwa_pe_block {
    bseq1_t *reads;
    char *storage[2];
    long counts[SWBWA_CPE_COUNT];
    int64_t bases[SWBWA_CPE_COUNT];
    int pairs, begin, end, slice;
    struct swbwa_pe_block *next;
} swbwa_pe_block_t;

/* Consume whole CPE slices by their summaries. Only the slice containing
 * the cutoff needs a walk over l_seq, and the crossing pair stays in it. */
static inline int64_t swbwa_pe_take(swbwa_pe_block_t *b, int64_t target)
{
    int64_t total = 0;
    b->begin = b->end;
    while (b->slice < SWBWA_CPE_COUNT && total < target) {
        long *count = &b->counts[b->slice];
        int64_t *bases = &b->bases[b->slice];
        if (*bases <= target - total) {
            total += *bases;
            b->end += *count;
            ++b->slice;
        } else {
            while (*count && total < target) {
                const bseq1_t *p = b->reads + 2 * b->end;
                int64_t n = (int64_t)p[0].l_seq + p[1].l_seq;
                total += n;
                *bases -= n;
                --*count;
                ++b->end;
            }
            if (!*count) ++b->slice;
        }
    }
    return total;
}

/* Gather only descriptors. The name, bases and quality strings stay in
 * the physical block and are never copied across a logical -K boundary. */
static inline int swbwa_pe_gather(const swbwa_pe_block_t *b, bseq1_t *dest,
                                  int pairs, int worker, int workers)
{
    int begin = (int)((int64_t)pairs * worker / workers);
    int end = (int)((int64_t)pairs * (worker + 1) / workers);
    int out = begin;
    for (int offset = 0; b && out < end; b = b->next) {
        int limit = offset + b->end - b->begin;
        if (out < limit) {
            int n = (limit < end ? limit : end) - out;
            memcpy(dest + 2*out, b->reads + 2*(b->begin + out - offset),
                   (size_t)(2*n) * sizeof(*dest));
            out += n;
        }
        offset = limit;
    }
    return out - begin;
}

#endif
