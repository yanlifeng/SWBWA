#ifndef SWBWA_INSERT_H
#define SWBWA_INSERT_H

/* Include after the host or CPE copy of bwamem.h. */

static inline int mem_infer_dir(int64_t l_pac, int64_t b1, int64_t b2, int64_t *dist)
{
	int64_t p2;
	int r1 = (b1 >= l_pac), r2 = (b2 >= l_pac);
	p2 = r1 == r2? b2 : (l_pac<<1) - 1 - b2; // p2 is the coordinate of read 2 on the read 1 strand
	*dist = p2 > b1? p2 - b1 : b1 - p2;
	return (r1 == r2? 0 : 1) ^ (p2 > b1? 0 : 3);
}

static inline int cal_sub(const mem_opt_t *opt, const mem_alnreg_v *r)
{
	int j;
	for (j = 1; j < r->n; ++j) { // choose unique alignment
		int b_max = r->a[j].qb > r->a[0].qb? r->a[j].qb : r->a[0].qb;
		int e_min = r->a[j].qe < r->a[0].qe? r->a[j].qe : r->a[0].qe;
		if (e_min > b_max) { // have overlap
			int min_l = r->a[j].qe - r->a[j].qb < r->a[0].qe - r->a[0].qb? r->a[j].qe - r->a[j].qb : r->a[0].qe - r->a[0].qb;
			if (e_min - b_max >= min_l * opt->mask_level) break; // significant overlap
		}
	}
	return j < r->n? r->a[j].score : opt->min_seed_len * opt->a;
}

/* One shared word per pair. Keep the private alignment vectors on the
 * CPE that owns them; zero means the pair is not a usable observation. */
static inline uint64_t swbwa_insert_sample(const mem_opt_t *opt, int64_t l_pac,
                                           const mem_alnreg_v pair[2])
{
    const mem_alnreg_v *a = &pair[0], *b = &pair[1];
    int64_t dist;
    int dir;
    if (!a->n || !b->n || a->a[0].rid != b->a[0].rid ||
        cal_sub(opt, a) > 0.8 * a->a[0].score ||
        cal_sub(opt, b) > 0.8 * b->a[0].score) return 0;
    dir = mem_infer_dir(l_pac, a->a[0].rb, b->a[0].rb, &dist);
    return dist > 0 && dist <= opt->max_ins ? ((uint64_t)dist << 2) | dir : 0;
}

#endif
