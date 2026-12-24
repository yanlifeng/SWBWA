#ifndef SWBWA_CROSS_LAYOUT_H
#define SWBWA_CROSS_LAYOUT_H

#include <stddef.h>
#include <stdint.h>

/* Preserve the linked low 26 bits on relocation. Some short calls also
 * wrap at a 24-bit byte boundary inside that larger window. */
#define SWBWA_CROSS_PC_BYTES ((uintptr_t)1 << 26)
#define SWBWA_CROSS_SHORT_WINDOW ((uintptr_t)1 << 24)

static inline int swbwa_cross_text_fits(uintptr_t address, size_t bytes)
{
    return bytes != 0 && bytes <= SWBWA_CROSS_SHORT_WINDOW &&
           (address & (SWBWA_CROSS_SHORT_WINDOW - 1)) <=
               SWBWA_CROSS_SHORT_WINDOW - bytes;
}

static inline uintptr_t swbwa_cross_relocation_padding(uintptr_t allocation,
                                                       uintptr_t linked_text)
{
    return (linked_text - allocation) & (SWBWA_CROSS_PC_BYTES - 1);
}

#endif
