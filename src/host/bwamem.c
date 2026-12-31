/* The MIT License

   Copyright (c) 2018-     Dana-Farber Cancer Institute
                 2009-2018 Broad Institute, Inc.
                 2008-2009 Genome Research Ltd. (GRL)

   Permission is hereby granted, free of charge, to any person obtaining
   a copy of this software and associated documentation files (the
   "Software"), to deal in the Software without restriction, including
   without limitation the rights to use, copy, modify, merge, publish,
   distribute, sublicense, and/or sell copies of the Software, and to
   permit persons to whom the Software is furnished to do so, subject to
   the following conditions:

   The above copyright notice and this permission notice shall be
   included in all copies or substantial portions of the Software.

   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
   EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
   NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS
   BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN
   ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
   CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
   SOFTWARE.
*/
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <assert.h>
#include <errno.h>
#include <inttypes.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <time.h>
#include <unistd.h>
#ifdef HAVE_PTHREAD
#include <pthread.h>
#endif

#include "kstring.h"
#include "bwamem.h"
#include "bntseq.h"
#include "ksw.h"
#include "kvec.h"
#include "ksort.h"
#include "utils.h"
#include "swbwa_config.h"
#include "swbwa_cpe.h"
#include "swbwa_pe_batch.h"
#if SWBWA_ENABLE_CODEC
#include <pthread.h>
#include "swbwa_codec_runtime.h"
#include "swbwa_pipeline.h"
#include "../gzip/codec_job.h"
#endif
#include "swbwa_cpe_layout.h"
#include "swbwa_cross_layout.h"
#include "swbwa_mpi.h"
#include "swbwa_output.h"
#include "swbwa_runtime.h"
#include "swbwa_cpe_profile.h"
#include "swbwa_host_prep.h"
#include "swbwa_host_workers.h"

#include "malloc_wrap.h"

#include <athread.h>

/* Theory on probability and scoring *ungapped* alignment
 *
 * s'(a,b) = log[P(b|a)/P(b)] = log[4P(b|a)], assuming uniform base distribution
 * s'(a,a) = log(4), s'(a,b) = log(4e/3), where e is the error rate
 *
 * Scale s'(a,b) to s(a,a) s.t. s(a,a)=x. Then s(a,b) = x*s'(a,b)/log(4), or conversely: s'(a,b)=s(a,b)*log(4)/x
 *
 * If the matching score is x and mismatch penalty is -y, we can compute error rate e:
 *   e = .75 * exp[-log(4) * y/x]
 *
 * log P(seq) = \sum_i log P(b_i|a_i) = \sum_i {s'(a,b) - log(4)}
 *   = \sum_i { s(a,b)*log(4)/x - log(4) } = log(4) * (S/x - l)
 *
 * where S=\sum_i s(a,b) is the alignment score. Converting to the phred scale:
 *   Q(seq) = -10/log(10) * log P(seq) = 10*log(4)/log(10) * (l - S/x) = 6.02 * (l - S/x)
 *
 *
 * Gap open (zero gap): q' = log[P(gap-open)], r' = log[P(gap-ext)] (see Durbin et al. (1998) Section 4.1)
 * Then q = x*log[P(gap-open)]/log(4), r = x*log[P(gap-ext)]/log(4)
 *
 * When there are gaps, l should be the length of alignment matches (i.e. the M operator in CIGAR)
 */

extern double t_work1;
extern double t_work2;

extern double t_work1_1;
extern double t_work1_2;
extern double t_work1_3;
extern double t_pe_candidates, t_pe_infer, t_pe_finish;
extern double t_work1_4;
extern double t_work1_5;
extern double t_work1_6;


extern double t_work2_1;
extern double t_work2_2;
extern double t_work2_3;
extern double t_work2_4;
extern double t_work2_5;







mem_opt_t *mem_opt_init()
{
	mem_opt_t *o;
	o = calloc(1, sizeof(mem_opt_t));
	o->flag = 0;
	o->a = 1; o->b = 4;
	o->o_del = o->o_ins = 6;
	o->e_del = o->e_ins = 1;
	o->w = 100;
	o->T = 30;
	o->zdrop = 100;
	o->pen_unpaired = 17;
	o->pen_clip5 = o->pen_clip3 = 5;

	o->max_mem_intv = 20;

	o->min_seed_len = 19;
	o->split_width = 10;
	o->max_occ = 500;
	o->max_chain_gap = 10000;
	o->max_ins = 10000;
	o->mask_level = 0.50;
	o->drop_ratio = 0.50;
	o->XA_drop_ratio = 0.80;
	o->split_factor = 1.5;
	o->chunk_size = 10000000;
	o->n_threads = 1;
	o->max_XA_hits = 5;
	o->max_XA_hits_alt = 200;
	o->max_matesw = 50;
	o->mask_level_redun = 0.95;
	o->min_chain_weight = 0;
	o->max_chain_extend = 1<<30;
	o->mapQ_coef_len = 50; o->mapQ_coef_fac = log(o->mapQ_coef_len);
	bwa_fill_scmat(o->a, o->b, o->mat);
	return o;
}

/***************************
 * Collection SA invervals *
 ***************************/

#define intv_lt(a, b) ((a).info < (b).info)
KSORT_INIT(mem_intv, bwtintv_t, intv_lt)

typedef struct {
	bwtintv_v mem, mem1, *tmpv[2];
} smem_aux_t;

static smem_aux_t *smem_aux_init()
{
	smem_aux_t *a;
	a = calloc(1, sizeof(smem_aux_t));
	a->tmpv[0] = calloc(1, sizeof(bwtintv_v));
	a->tmpv[1] = calloc(1, sizeof(bwtintv_v));
	return a;
}

static void smem_aux_destroy(smem_aux_t *a)
{	
	free(a->tmpv[0]->a); free(a->tmpv[0]);
	free(a->tmpv[1]->a); free(a->tmpv[1]);
	free(a->mem.a); free(a->mem1.a);
	free(a);
}

static void mem_collect_intv(const mem_opt_t *opt, const bwt_t *bwt, int len, const uint8_t *seq, smem_aux_t *a)
{
	int i, k, x = 0, old_n;
	int start_width = 1;
	int split_len = (int)(opt->min_seed_len * opt->split_factor + .499);
	a->mem.n = 0;
	// first pass: find all SMEMs
	while (x < len) {
		if (seq[x] < 4) {
			x = bwt_smem1(bwt, len, seq, x, start_width, &a->mem1, a->tmpv);
			for (i = 0; i < a->mem1.n; ++i) {
				bwtintv_t *p = &a->mem1.a[i];
				int slen = (uint32_t)p->info - (p->info>>32); // seed length
				if (slen >= opt->min_seed_len)
					kv_push(bwtintv_t, a->mem, *p);
			}
		} else ++x;
	}
	// second pass: find MEMs inside a long SMEM
	old_n = a->mem.n;
	for (k = 0; k < old_n; ++k) {
		bwtintv_t *p = &a->mem.a[k];
		int start = p->info>>32, end = (int32_t)p->info;
		if (end - start < split_len || p->x[2] > opt->split_width) continue;
		bwt_smem1(bwt, len, seq, (start + end)>>1, p->x[2]+1, &a->mem1, a->tmpv);
		for (i = 0; i < a->mem1.n; ++i)
			if ((uint32_t)a->mem1.a[i].info - (a->mem1.a[i].info>>32) >= opt->min_seed_len)
				kv_push(bwtintv_t, a->mem, a->mem1.a[i]);
	}
	// third pass: LAST-like
	if (opt->max_mem_intv > 0) {
		x = 0;
		while (x < len) {
			if (seq[x] < 4) {
				if (1) {
					bwtintv_t m;
					x = bwt_seed_strategy1(bwt, len, seq, x, opt->min_seed_len, opt->max_mem_intv, &m);
					if (m.x[2] > 0) kv_push(bwtintv_t, a->mem, m);
				} else { // for now, we never come to this block which is slower
					x = bwt_smem1a(bwt, len, seq, x, start_width, opt->max_mem_intv, &a->mem1, a->tmpv);
					for (i = 0; i < a->mem1.n; ++i)
						kv_push(bwtintv_t, a->mem, a->mem1.a[i]);
				}
			} else ++x;
		}
	}
	// sort
	ks_introsort(mem_intv, a->mem.n, a->mem.a);
}

/************
 * Chaining *
 ************/

typedef struct {
	int64_t rbeg;
	int32_t qbeg, len;
	int score;
} mem_seed_t; // unaligned memory

typedef struct {
	int n, m, first, rid;
	uint32_t w:29, kept:2, is_alt:1;
	float frac_rep;
	int64_t pos;
	mem_seed_t *seeds;
} mem_chain_t;

typedef struct { size_t n, m; mem_chain_t *a;  } mem_chain_v;

#include "kbtree.h"

#define chain_cmp(a, b) (((b).pos < (a).pos) - ((a).pos < (b).pos))
KBTREE_INIT(chn, mem_chain_t, chain_cmp)

// return 1 if the seed is merged into the chain
static int test_and_merge(const mem_opt_t *opt, int64_t l_pac, mem_chain_t *c, const mem_seed_t *p, int seed_rid)
{
	int64_t qend, rend, x, y;
	const mem_seed_t *last = &c->seeds[c->n-1];
	qend = last->qbeg + last->len;
	rend = last->rbeg + last->len;
	if (seed_rid != c->rid) return 0; // different chr; request a new chain
	if (p->qbeg >= c->seeds[0].qbeg && p->qbeg + p->len <= qend && p->rbeg >= c->seeds[0].rbeg && p->rbeg + p->len <= rend)
		return 1; // contained seed; do nothing
	if ((last->rbeg < l_pac || c->seeds[0].rbeg < l_pac) && p->rbeg >= l_pac) return 0; // don't chain if on different strand
	x = p->qbeg - last->qbeg; // always non-negtive
	y = p->rbeg - last->rbeg;
	if (y >= 0 && x - y <= opt->w && y - x <= opt->w && x - last->len < opt->max_chain_gap && y - last->len < opt->max_chain_gap) { // grow the chain
		if (c->n == c->m) {
			c->m <<= 1;
			c->seeds = realloc(c->seeds, c->m * sizeof(mem_seed_t));
		}
		c->seeds[c->n++] = *p;
		return 1;
	}
	return 0; // request to add a new chain
}

int mem_chain_weight(const mem_chain_t *c)
{
	int64_t end;
	int j, w = 0, tmp;
	for (j = 0, end = 0; j < c->n; ++j) {
		const mem_seed_t *s = &c->seeds[j];
		if (s->qbeg >= end) w += s->len;
		else if (s->qbeg + s->len > end) w += s->qbeg + s->len - end;
		end = end > s->qbeg + s->len? end : s->qbeg + s->len;
	}
	tmp = w; w = 0;
	for (j = 0, end = 0; j < c->n; ++j) {
		const mem_seed_t *s = &c->seeds[j];
		if (s->rbeg >= end) w += s->len;
		else if (s->rbeg + s->len > end) w += s->rbeg + s->len - end;
		end = end > s->rbeg + s->len? end : s->rbeg + s->len;
	}
	w = w < tmp? w : tmp;
	return w < 1<<30? w : (1<<30)-1;
}

void mem_print_chain(const bntseq_t *bns, mem_chain_v *chn)
{
	int i, j;
	for (i = 0; i < chn->n; ++i) {
		mem_chain_t *p = &chn->a[i];
		err_printf("* Found CHAIN(%d): n=%d; weight=%d", i, p->n, mem_chain_weight(p));
		for (j = 0; j < p->n; ++j) {
			bwtint_t pos;
			int is_rev;
			pos = bns_depos(bns, p->seeds[j].rbeg, &is_rev);
			if (is_rev) pos -= p->seeds[j].len - 1;
			err_printf("\t%d;%d;%d,%ld(%s:%c%ld)", p->seeds[j].score, p->seeds[j].len, p->seeds[j].qbeg, (long)p->seeds[j].rbeg, bns->anns[p->rid].name, "+-"[is_rev], (long)(pos - bns->anns[p->rid].offset) + 1);
		}
		err_putchar('\n');
	}
}

mem_chain_v mem_chain(const mem_opt_t *opt, const bwt_t *bwt, const bntseq_t *bns, int len, const uint8_t *seq, void *buf)
{
	int i, b, e, l_rep;
	int64_t l_pac = bns->l_pac;
	mem_chain_v chain;
	kbtree_t(chn) *tree;
	smem_aux_t *aux;

	kv_init(chain);
	if (len < opt->min_seed_len) return chain; // if the query is shorter than the seed length, no match
	tree = kb_init(chn, KB_DEFAULT_SIZE);

	aux = buf? (smem_aux_t*)buf : smem_aux_init();
    int max_s_size = opt->max_occ;
	mem_collect_intv(opt, bwt, len, seq, aux);
	for (i = 0, b = e = l_rep = 0; i < aux->mem.n; ++i) { // compute frac_rep
		bwtintv_t *p = &aux->mem.a[i];
        if(p->x[2] > max_s_size) max_s_size = p->x[2];
		int sb = (p->info>>32), se = (uint32_t)p->info;
		if (p->x[2] <= opt->max_occ) continue;
		if (sb > e) l_rep += e - b, b = sb, e = se;
		else e = e > se? e : se;
	}
	l_rep += e - b;


	for (i = 0; i < aux->mem.n; ++i) {
		bwtintv_t *p = &aux->mem.a[i];
		int step, count, slen = (uint32_t)p->info - (p->info>>32); // seed length
		int64_t k;
		// if (slen < opt->min_seed_len) continue; // ignore if too short or too repetitive
		step = p->x[2] > opt->max_occ? p->x[2] / opt->max_occ : 1;
		for (k = count = 0; k < p->x[2] && count < opt->max_occ; k += step, ++count) {
			mem_chain_t tmp, *lower, *upper;
			mem_seed_t s;
			int rid, to_add = 0;
			s.rbeg = tmp.pos = bwt_sa(bwt, p->x[0] + k); // this is the base coordinate in the forward-reverse reference
			s.qbeg = p->info>>32;
			s.score= s.len = slen;
			rid = bns_intv2rid(bns, s.rbeg, s.rbeg + s.len);
			if (rid < 0) continue; // bridging multiple reference sequences or the forward-reverse boundary; TODO: split the seed; don't discard it!!!
			if (kb_size(tree)) {
				kb_intervalp(chn, tree, &tmp, &lower, &upper); // find the closest chain
				if (!lower || !test_and_merge(opt, l_pac, lower, &s, rid)) to_add = 1;
			} else to_add = 1;
			if (to_add) { // add the seed as a new chain
				tmp.n = 1; tmp.m = 4;
				tmp.seeds = calloc(tmp.m, sizeof(mem_seed_t));
				tmp.seeds[0] = s;
				tmp.rid = rid;
				tmp.is_alt = !!bns->anns[rid].is_alt;
				kb_putp(chn, tree, &tmp);
			}
		}
	}

	if (buf == 0) smem_aux_destroy(aux);

	kv_resize(mem_chain_t, chain, kb_size(tree));

	#define traverse_func(p_) (chain.a[chain.n++] = *(p_))
	__kb_traverse(mem_chain_t, tree, traverse_func);
	#undef traverse_func

	for (i = 0; i < chain.n; ++i) chain.a[i].frac_rep = (float)l_rep / len;
	if (bwa_verbose >= 4) printf("* fraction of repetitive seeds: %.3f\n", (float)l_rep / len);

	kb_destroy(chn, tree);
	return chain;
}

/********************
 * Filtering chains *
 ********************/

#define chn_beg(ch) ((ch).seeds->qbeg)
#define chn_end(ch) ((ch).seeds[(ch).n-1].qbeg + (ch).seeds[(ch).n-1].len)

#define flt_lt(a, b) ((a).w > (b).w)
KSORT_INIT(mem_flt, mem_chain_t, flt_lt)

int mem_chain_flt(const mem_opt_t *opt, int n_chn, mem_chain_t *a)
{
	int i, k;
	kvec_t(int) chains = {0,0,0}; // this keeps int indices of the non-overlapping chains
	if (n_chn == 0) return 0; // no need to filter
	// compute the weight of each chain and drop chains with small weight
	for (i = k = 0; i < n_chn; ++i) {
		mem_chain_t *c = &a[i];
		c->first = -1; c->kept = 0;
		c->w = mem_chain_weight(c);
		if (c->w < opt->min_chain_weight) free(c->seeds);
		else a[k++] = *c;
	}
	n_chn = k;
	ks_introsort(mem_flt, n_chn, a);
	// pairwise chain comparisons
	a[0].kept = 3;
	kv_push(int, chains, 0);
	for (i = 1; i < n_chn; ++i) {
		int large_ovlp = 0;
		for (k = 0; k < chains.n; ++k) {
			int j = chains.a[k];
			int b_max = chn_beg(a[j]) > chn_beg(a[i])? chn_beg(a[j]) : chn_beg(a[i]);
			int e_min = chn_end(a[j]) < chn_end(a[i])? chn_end(a[j]) : chn_end(a[i]);
			if (e_min > b_max && (!a[j].is_alt || a[i].is_alt)) { // have overlap; don't consider ovlp where the kept chain is ALT while the current chain is primary
				int li = chn_end(a[i]) - chn_beg(a[i]);
				int lj = chn_end(a[j]) - chn_beg(a[j]);
				int min_l = li < lj? li : lj;
				if (e_min - b_max >= min_l * opt->mask_level && min_l < opt->max_chain_gap) { // significant overlap
					large_ovlp = 1;
					if (a[j].first < 0) a[j].first = i; // keep the first shadowed hit s.t. mapq can be more accurate
					if (a[i].w < a[j].w * opt->drop_ratio && a[j].w - a[i].w >= opt->min_seed_len<<1)
						break;
				}
			}
		}
		if (k == chains.n) {
			kv_push(int, chains, i);
			a[i].kept = large_ovlp? 2 : 3;
		}
	}
	for (i = 0; i < chains.n; ++i) {
		mem_chain_t *c = &a[chains.a[i]];
		if (c->first >= 0) a[c->first].kept = 1;
	}
	free(chains.a);
	for (i = k = 0; i < n_chn; ++i) { // don't extend more than opt->max_chain_extend .kept=1/2 chains
		if (a[i].kept == 0 || a[i].kept == 3) continue;
		if (++k >= opt->max_chain_extend) break;
	}
	for (; i < n_chn; ++i)
		if (a[i].kept < 3) a[i].kept = 0;
	for (i = k = 0; i < n_chn; ++i) { // free discarded chains
		mem_chain_t *c = &a[i];
		if (c->kept == 0) free(c->seeds);
		else a[k++] = a[i];
	}
	return k;
}

/******************************
 * De-overlap single-end hits *
 ******************************/

#define alnreg_slt2(a, b) ((a).re < (b).re)
KSORT_INIT(mem_ars2, mem_alnreg_t, alnreg_slt2)

#define alnreg_slt(a, b) ((a).score > (b).score || ((a).score == (b).score && ((a).rb < (b).rb || ((a).rb == (b).rb && (a).qb < (b).qb))))
KSORT_INIT(mem_ars, mem_alnreg_t, alnreg_slt)

#define alnreg_hlt(a, b)  ((a).score > (b).score || ((a).score == (b).score && ((a).is_alt < (b).is_alt || ((a).is_alt == (b).is_alt && (a).hash < (b).hash))))
KSORT_INIT(mem_ars_hash, mem_alnreg_t, alnreg_hlt)

#define alnreg_hlt2(a, b) ((a).is_alt < (b).is_alt || ((a).is_alt == (b).is_alt && ((a).score > (b).score || ((a).score == (b).score && (a).hash < (b).hash))))
KSORT_INIT(mem_ars_hash2, mem_alnreg_t, alnreg_hlt2)

#define PATCH_MAX_R_BW 0.05f
#define PATCH_MIN_SC_RATIO 0.90f

int mem_patch_reg(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, uint8_t *query, const mem_alnreg_t *a, const mem_alnreg_t *b, int *_w)
{
	int w, score, q_s, r_s;
	double r;
	if (bns == 0 || pac == 0 || query == 0) return 0;
	assert(a->rid == b->rid && a->rb <= b->rb);
	if (a->rb < bns->l_pac && b->rb >= bns->l_pac) return 0; // on different strands
	if (a->qb >= b->qb || a->qe >= b->qe || a->re >= b->re) return 0; // not colinear
	w = (a->re - b->rb) - (a->qe - b->qb); // required bandwidth
	w = w > 0? w : -w; // l = abs(l)
	r = (double)(a->re - b->rb) / (b->re - a->rb) - (double)(a->qe - b->qb) / (b->qe - a->qb); // relative bandwidth
	r = r > 0.? r : -r; // r = fabs(r)
	if (bwa_verbose >= 4)
		printf("* potential hit merge between [%d,%d)<=>[%ld,%ld) and [%d,%d)<=>[%ld,%ld), @ %s; w=%d, r=%.4g\n",
			   a->qb, a->qe, (long)a->rb, (long)a->re, b->qb, b->qe, (long)b->rb, (long)b->re, bns->anns[a->rid].name, w, r);
	if (a->re < b->rb || a->qe < b->qb) { // no overlap on query or on ref
		if (w > opt->w<<1 || r >= PATCH_MAX_R_BW) return 0; // the bandwidth or the relative bandwidth is too large
	} else if (w > opt->w<<2 || r >= PATCH_MAX_R_BW*2) return 0; // more permissive if overlapping on both ref and query
	// global alignment
	w += a->w + b->w;
	w = w < opt->w<<2? w : opt->w<<2;
	if (bwa_verbose >= 4) printf("* test potential hit merge with global alignment; w=%d\n", w);
	bwa_gen_cigar2(opt->mat, opt->o_del, opt->e_del, opt->o_ins, opt->e_ins, w, bns->l_pac, pac, b->qe - a->qb, query + a->qb, a->rb, b->re, &score, 0, 0);
	q_s = (int)((double)(b->qe - a->qb) / ((b->qe - b->qb) + (a->qe - a->qb)) * (b->score + a->score) + .499); // predicted score from query
	r_s = (int)((double)(b->re - a->rb) / ((b->re - b->rb) + (a->re - a->rb)) * (b->score + a->score) + .499); // predicted score from ref
	if (bwa_verbose >= 4) printf("* score=%d;(%d,%d)\n", score, q_s, r_s);
	if ((double)score / (q_s > r_s? q_s : r_s) < PATCH_MIN_SC_RATIO) return 0;
	*_w = w;
	return score;
}

int mem_sort_dedup_patch(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, uint8_t *query, int n, mem_alnreg_t *a)
{
	int m, i, j;
	if (n <= 1) return n;
	ks_introsort(mem_ars2, n, a); // sort by the END position, not START!
	for (i = 0; i < n; ++i) a[i].n_comp = 1;
	for (i = 1; i < n; ++i) {
		mem_alnreg_t *p = &a[i];
		if (p->rid != a[i-1].rid || p->rb >= a[i-1].re + opt->max_chain_gap) continue; // then no need to go into the loop below
		for (j = i - 1; j >= 0 && p->rid == a[j].rid && p->rb < a[j].re + opt->max_chain_gap; --j) {
			mem_alnreg_t *q = &a[j];
			int64_t or, oq, mr, mq;
			int score, w;
			if (q->qe == q->qb) continue; // a[j] has been excluded
			or = q->re - p->rb; // overlap length on the reference
			oq = q->qb < p->qb? q->qe - p->qb : p->qe - q->qb; // overlap length on the query
			mr = q->re - q->rb < p->re - p->rb? q->re - q->rb : p->re - p->rb; // min ref len in alignment
			mq = q->qe - q->qb < p->qe - p->qb? q->qe - q->qb : p->qe - p->qb; // min qry len in alignment
			if (or > opt->mask_level_redun * mr && oq > opt->mask_level_redun * mq) { // one of the hits is redundant
				if (p->score < q->score) {
					p->qe = p->qb;
					break;
				} else q->qe = q->qb;
			} else if (q->rb < p->rb && (score = mem_patch_reg(opt, bns, pac, query, q, p, &w)) > 0) { // then merge q into p
				p->n_comp += q->n_comp + 1;
				p->seedcov = p->seedcov > q->seedcov? p->seedcov : q->seedcov;
				p->sub = p->sub > q->sub? p->sub : q->sub;
				p->csub = p->csub > q->csub? p->csub : q->csub;
				p->qb = q->qb, p->rb = q->rb;
				p->truesc = p->score = score;
				p->w = w;
				q->qb = q->qe;
			}
		}
	}
	for (i = 0, m = 0; i < n; ++i) // exclude identical hits
		if (a[i].qe > a[i].qb) {
			if (m != i) a[m++] = a[i];
			else ++m;
		}
	n = m;
	ks_introsort(mem_ars, n, a);
	for (i = 1; i < n; ++i) { // mark identical hits
		if (a[i].score == a[i-1].score && a[i].rb == a[i-1].rb && a[i].qb == a[i-1].qb)
			a[i].qe = a[i].qb;
	}
	for (i = 1, m = 1; i < n; ++i) // exclude identical hits
		if (a[i].qe > a[i].qb) {
			if (m != i) a[m++] = a[i];
			else ++m;
		}
	return m;
}

typedef kvec_t(int) int_v;

static void mem_mark_primary_se_core(const mem_opt_t *opt, int n, mem_alnreg_t *a, int_v *z)
{ // similar to the loop in mem_chain_flt()
	int i, k, tmp;
	tmp = opt->a + opt->b;
	tmp = opt->o_del + opt->e_del > tmp? opt->o_del + opt->e_del : tmp;
	tmp = opt->o_ins + opt->e_ins > tmp? opt->o_ins + opt->e_ins : tmp;
	z->n = 0;
	kv_push(int, *z, 0);
	for (i = 1; i < n; ++i) {
		for (k = 0; k < z->n; ++k) {
			int j = z->a[k];
			int b_max = a[j].qb > a[i].qb? a[j].qb : a[i].qb;
			int e_min = a[j].qe < a[i].qe? a[j].qe : a[i].qe;
			if (e_min > b_max) { // have overlap
				int min_l = a[i].qe - a[i].qb < a[j].qe - a[j].qb? a[i].qe - a[i].qb : a[j].qe - a[j].qb;
				if (e_min - b_max >= min_l * opt->mask_level) { // significant overlap
					if (a[j].sub == 0) a[j].sub = a[i].score;
					if (a[j].score - a[i].score <= tmp && (a[j].is_alt || !a[i].is_alt))
						++a[j].sub_n;
					break;
				}
			}
		}
		if (k == z->n) {
            kv_push(int, *z, i);
        }
		else a[i].secondary = z->a[k];
	}
}

int mem_mark_primary_se(const mem_opt_t *opt, int n, mem_alnreg_t *a, int64_t id)
{
	int i, n_pri;
	int_v z = {0,0,0};
	if (n == 0) return 0;
	for (i = n_pri = 0; i < n; ++i) {
		a[i].sub = a[i].alt_sc = 0, a[i].secondary = a[i].secondary_all = -1, a[i].hash = hash_64(id+i);
		if (!a[i].is_alt) ++n_pri;
	}
	ks_introsort(mem_ars_hash, n, a);
	mem_mark_primary_se_core(opt, n, a, &z);
	for (i = 0; i < n; ++i) {
		mem_alnreg_t *p = &a[i];
		p->secondary_all = i; // keep the rank in the first round
		if (!p->is_alt && p->secondary >= 0 && a[p->secondary].is_alt)
			p->alt_sc = a[p->secondary].score;
	}
	if (n_pri >= 0 && n_pri < n) {
		kv_resize(int, z, n);
		if (n_pri > 0) ks_introsort(mem_ars_hash2, n, a);
		for (i = 0; i < n; ++i) z.a[a[i].secondary_all] = i;
		for (i = 0; i < n; ++i) {
			if (a[i].secondary >= 0) {
				a[i].secondary_all = z.a[a[i].secondary];
				if (a[i].is_alt) a[i].secondary = INT_MAX;
			} else a[i].secondary_all = -1;
		}
		if (n_pri > 0) { // mark primary for hits to the primary assembly only
			for (i = 0; i < n_pri; ++i) a[i].sub = 0, a[i].secondary = -1;
			mem_mark_primary_se_core(opt, n_pri, a, &z);
		}
	} else {
		for (i = 0; i < n; ++i)
			a[i].secondary_all = a[i].secondary;
	}
	free(z.a);
	return n_pri;
}

/*********************************
 * Test if a seed is good enough *
 *********************************/

#define MEM_SHORT_EXT 50
#define MEM_SHORT_LEN 200

#define MEM_HSP_COEF 1.1f
#define MEM_MINSC_COEF 5.5f
#define MEM_SEEDSW_COEF 0.05f

int mem_seed_sw(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, int l_query, const uint8_t *query, const mem_seed_t *s)
{
	int qb, qe, rid;
	int64_t rb, re, mid, l_pac = bns->l_pac;
	uint8_t *rseq = 0;
	kswr_t x;

	if (s->len >= MEM_SHORT_LEN) return -1; // the seed is longer than the max-extend; no need to do SW
	qb = s->qbeg, qe = s->qbeg + s->len;
	rb = s->rbeg, re = s->rbeg + s->len;
	mid = (rb + re) >> 1;
	qb -= MEM_SHORT_EXT; qb = qb > 0? qb : 0;
	qe += MEM_SHORT_EXT; qe = qe < l_query? qe : l_query;
	rb -= MEM_SHORT_EXT; rb = rb > 0? rb : 0;
	re += MEM_SHORT_EXT; re = re < l_pac<<1? re : l_pac<<1;
	if (rb < l_pac && l_pac < re) {
		if (mid < l_pac) re = l_pac;
		else rb = l_pac;
	}
	if (qe - qb >= MEM_SHORT_LEN || re - rb >= MEM_SHORT_LEN) return -1; // the seed seems good enough; no need to do SW

	rseq = bns_fetch_seq(bns, pac, &rb, mid, &re, &rid);
	x = ksw_align2(qe - qb, (uint8_t*)query + qb, re - rb, rseq, 5, opt->mat, opt->o_del, opt->e_del, opt->o_ins, opt->e_ins, KSW_XSTART, 0);
	free(rseq);
	return x.score;
}

void mem_flt_chained_seeds(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, int l_query, const uint8_t *query, int n_chn, mem_chain_t *a)
{
	double min_l = opt->min_chain_weight? MEM_HSP_COEF * opt->min_chain_weight : MEM_MINSC_COEF * log(l_query);
	int i, j, k, min_HSP_score = (int)(opt->a * min_l + .499);
	if (min_l > MEM_SEEDSW_COEF * l_query) return; // don't run the following for short reads
	for (i = 0; i < n_chn; ++i) {
		mem_chain_t *c = &a[i];
		for (j = k = 0; j < c->n; ++j) {
			mem_seed_t *s = &c->seeds[j];
			s->score = mem_seed_sw(opt, bns, pac, l_query, query, s);
			if (s->score < 0 || s->score >= min_HSP_score) {
				s->score = s->score < 0? s->len * opt->a : s->score;
				c->seeds[k++] = *s;
			}
		}
		c->n = k;
	}
}

/****************************************
 * Construct the alignment from a chain *
 ****************************************/

static inline int cal_max_gap(const mem_opt_t *opt, int qlen)
{
	int l_del = (int)((double)(qlen * opt->a - opt->o_del) / opt->e_del + 1.);
	int l_ins = (int)((double)(qlen * opt->a - opt->o_ins) / opt->e_ins + 1.);
	int l = l_del > l_ins? l_del : l_ins;
	l = l > 1? l : 1;
	return l < opt->w<<1? l : opt->w<<1;
}

#define MAX_BAND_TRY  2

void mem_chain2aln(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, int l_query, const uint8_t *query, const mem_chain_t *c, mem_alnreg_v *av)
{
	int i, k, rid, max_off[2], aw[2]; // aw: actual bandwidth used in extension
	int64_t l_pac = bns->l_pac, rmax[2], tmp, max = 0;
	const mem_seed_t *s;
	uint8_t *rseq = 0;
	uint64_t *srt;

	if (c->n == 0) return;
	// get the max possible span
	rmax[0] = l_pac<<1; rmax[1] = 0;
	for (i = 0; i < c->n; ++i) {
		int64_t b, e;
		const mem_seed_t *t = &c->seeds[i];
		b = t->rbeg - (t->qbeg + cal_max_gap(opt, t->qbeg));
		e = t->rbeg + t->len + ((l_query - t->qbeg - t->len) + cal_max_gap(opt, l_query - t->qbeg - t->len));
		rmax[0] = rmax[0] < b? rmax[0] : b;
		rmax[1] = rmax[1] > e? rmax[1] : e;
		if (t->len > max) max = t->len;
	}
	rmax[0] = rmax[0] > 0? rmax[0] : 0;
	rmax[1] = rmax[1] < l_pac<<1? rmax[1] : l_pac<<1;
	if (rmax[0] < l_pac && l_pac < rmax[1]) { // crossing the forward-reverse boundary; then choose one side
		if (c->seeds[0].rbeg < l_pac) rmax[1] = l_pac; // this works because all seeds are guaranteed to be on the same strand
		else rmax[0] = l_pac;
	}
	// retrieve the reference sequence
	rseq = bns_fetch_seq(bns, pac, &rmax[0], c->seeds[0].rbeg, &rmax[1], &rid);
	assert(c->rid == rid);

	srt = malloc(c->n * 8);
	for (i = 0; i < c->n; ++i)
		srt[i] = (uint64_t)c->seeds[i].score<<32 | i;
	ks_introsort_64(c->n, srt);

	for (k = c->n - 1; k >= 0; --k) {
		mem_alnreg_t *a;
		s = &c->seeds[(uint32_t)srt[k]];

		for (i = 0; i < av->n; ++i) { // test whether extension has been made before
			mem_alnreg_t *p = &av->a[i];
			int64_t rd;
			int qd, w, max_gap;
			if (s->rbeg < p->rb || s->rbeg + s->len > p->re || s->qbeg < p->qb || s->qbeg + s->len > p->qe) continue; // not fully contained
			if (s->len - p->seedlen0 > .1 * l_query) continue; // this seed may give a better alignment
			// qd: distance ahead of the seed on query; rd: on reference
			qd = s->qbeg - p->qb; rd = s->rbeg - p->rb;
			max_gap = cal_max_gap(opt, qd < rd? qd : rd); // the maximal gap allowed in regions ahead of the seed
			w = max_gap < p->w? max_gap : p->w; // bounded by the band width
			if (qd - rd < w && rd - qd < w) break; // the seed is "around" a previous hit
			// similar to the previous four lines, but this time we look at the region behind
			qd = p->qe - (s->qbeg + s->len); rd = p->re - (s->rbeg + s->len);
			max_gap = cal_max_gap(opt, qd < rd? qd : rd);
			w = max_gap < p->w? max_gap : p->w;
			if (qd - rd < w && rd - qd < w) break;
		}
		if (i < av->n) { // the seed is (almost) contained in an existing alignment; further testing is needed to confirm it is not leading to a different aln
			if (bwa_verbose >= 4)
				printf("** Seed(%d) [%ld;%ld,%ld] is almost contained in an existing alignment [%d,%d) <=> [%ld,%ld)\n",
					   k, (long)s->len, (long)s->qbeg, (long)s->rbeg, av->a[i].qb, av->a[i].qe, (long)av->a[i].rb, (long)av->a[i].re);
			for (i = k + 1; i < c->n; ++i) { // check overlapping seeds in the same chain
				const mem_seed_t *t;
				if (srt[i] == 0) continue;
				t = &c->seeds[(uint32_t)srt[i]];
				if (t->len < s->len * .95) continue; // only check overlapping if t is long enough; TODO: more efficient by early stopping
				if (s->qbeg <= t->qbeg && s->qbeg + s->len - t->qbeg >= s->len>>2 && t->qbeg - s->qbeg != t->rbeg - s->rbeg) break;
				if (t->qbeg <= s->qbeg && t->qbeg + t->len - s->qbeg >= s->len>>2 && s->qbeg - t->qbeg != s->rbeg - t->rbeg) break;
			}
			if (i == c->n) { // no overlapping seeds; then skip extension
				srt[k] = 0; // mark that seed extension has not been performed
				continue;
			}
			if (bwa_verbose >= 4)
				printf("** Seed(%d) might lead to a different alignment even though it is contained. Extension will be performed.\n", k);
		}

		a = kv_pushp(mem_alnreg_t, *av);
		memset(a, 0, sizeof(mem_alnreg_t));
		a->w = aw[0] = aw[1] = opt->w;
		a->score = a->truesc = -1;
		a->rid = c->rid;

		if (bwa_verbose >= 4) err_printf("** ---> Extending from seed(%d) [%ld;%ld,%ld] @ %s <---\n", k, (long)s->len, (long)s->qbeg, (long)s->rbeg, bns->anns[c->rid].name);
		if (s->qbeg) { // left extension
			uint8_t *rs, *qs;
			int qle, tle, gtle, gscore;
			qs = malloc(s->qbeg);
			for (i = 0; i < s->qbeg; ++i) qs[i] = query[s->qbeg - 1 - i];
			tmp = s->rbeg - rmax[0];
			rs = malloc(tmp);
			for (i = 0; i < tmp; ++i) rs[i] = rseq[tmp - 1 - i];
			for (i = 0; i < MAX_BAND_TRY; ++i) {
				int prev = a->score;
				aw[0] = opt->w << i;
				if (bwa_verbose >= 4) {
					int j;
					printf("*** Left ref:   "); for (j = 0; j < tmp; ++j) putchar("ACGTN"[(int)rs[j]]); putchar('\n');
					printf("*** Left query: "); for (j = 0; j < s->qbeg; ++j) putchar("ACGTN"[(int)qs[j]]); putchar('\n');
				}
				a->score = ksw_extend2(s->qbeg, qs, tmp, rs, 5, opt->mat, opt->o_del, opt->e_del, opt->o_ins, opt->e_ins, aw[0], opt->pen_clip5, opt->zdrop, s->len * opt->a, &qle, &tle, &gtle, &gscore, &max_off[0]);
				if (bwa_verbose >= 4) { printf("*** Left extension: prev_score=%d; score=%d; bandwidth=%d; max_off_diagonal_dist=%d\n", prev, a->score, aw[0], max_off[0]); fflush(stdout); }
				if (a->score == prev || max_off[0] < (aw[0]>>1) + (aw[0]>>2)) break;
			}
			// check whether we prefer to reach the end of the query
			if (gscore <= 0 || gscore <= a->score - opt->pen_clip5) { // local extension
				a->qb = s->qbeg - qle, a->rb = s->rbeg - tle;
				a->truesc = a->score;
			} else { // to-end extension
				a->qb = 0, a->rb = s->rbeg - gtle;
				a->truesc = gscore;
			}
			free(qs); free(rs);
		} else a->score = a->truesc = s->len * opt->a, a->qb = 0, a->rb = s->rbeg;

		if (s->qbeg + s->len != l_query) { // right extension
			int qle, tle, qe, re, gtle, gscore, sc0 = a->score;
			qe = s->qbeg + s->len;
			re = s->rbeg + s->len - rmax[0];
			assert(re >= 0);
			for (i = 0; i < MAX_BAND_TRY; ++i) {
				int prev = a->score;
				aw[1] = opt->w << i;
				if (bwa_verbose >= 4) {
					int j;
					printf("*** Right ref:   "); for (j = 0; j < rmax[1] - rmax[0] - re; ++j) putchar("ACGTN"[(int)rseq[re+j]]); putchar('\n');
					printf("*** Right query: "); for (j = 0; j < l_query - qe; ++j) putchar("ACGTN"[(int)query[qe+j]]); putchar('\n');
				}
				a->score = ksw_extend2(l_query - qe, query + qe, rmax[1] - rmax[0] - re, rseq + re, 5, opt->mat, opt->o_del, opt->e_del, opt->o_ins, opt->e_ins, aw[1], opt->pen_clip3, opt->zdrop, sc0, &qle, &tle, &gtle, &gscore, &max_off[1]);
				if (bwa_verbose >= 4) { printf("*** Right extension: prev_score=%d; score=%d; bandwidth=%d; max_off_diagonal_dist=%d\n", prev, a->score, aw[1], max_off[1]); fflush(stdout); }
				if (a->score == prev || max_off[1] < (aw[1]>>1) + (aw[1]>>2)) break;
			}
			// similar to the above
			if (gscore <= 0 || gscore <= a->score - opt->pen_clip3) { // local extension
				a->qe = qe + qle, a->re = rmax[0] + re + tle;
				a->truesc += a->score - sc0;
			} else { // to-end extension
				a->qe = l_query, a->re = rmax[0] + re + gtle;
				a->truesc += gscore - sc0;
			}
		} else a->qe = l_query, a->re = s->rbeg + s->len;
		if (bwa_verbose >= 4) printf("*** Added alignment region: [%d,%d) <=> [%ld,%ld); score=%d; {left,right}_bandwidth={%d,%d}\n", a->qb, a->qe, (long)a->rb, (long)a->re, a->score, aw[0], aw[1]);

		// compute seedcov
		for (i = 0, a->seedcov = 0; i < c->n; ++i) {
			const mem_seed_t *t = &c->seeds[i];
			if (t->qbeg >= a->qb && t->qbeg + t->len <= a->qe && t->rbeg >= a->rb && t->rbeg + t->len <= a->re) // seed fully contained
				a->seedcov += t->len; // this is not very accurate, but for approx. mapQ, this is good enough
		}
		a->w = aw[0] > aw[1]? aw[0] : aw[1];
		a->seedlen0 = s->len;

		a->frac_rep = c->frac_rep;
	}
	free(srt); free(rseq);
}

/*****************************
 * Basic hit->SAM conversion *
 *****************************/

static inline int infer_bw(int l1, int l2, int score, int a, int q, int r)
{
	int w;
	if (l1 == l2 && l1 * a - score < (q + r - a)<<1) return 0; // to get equal alignment length, we need at least two gaps
	w = ((double)((l1 < l2? l1 : l2) * a - score - q) / r + 2.);
	if (w < abs(l1 - l2)) w = abs(l1 - l2);
	return w;
}

static inline int get_rlen(int n_cigar, const uint32_t *cigar)
{
	int k, l;
	for (k = l = 0; k < n_cigar; ++k) {
		int op = cigar[k]&0xf;
		if (op == 0 || op == 2)
			l += cigar[k]>>4;
	}
	return l;
}

static inline void add_cigar(const mem_opt_t *opt, mem_aln_t *p, kstring_t *str, int which)
{
	int i;
	if (p->n_cigar) { // aligned
		for (i = 0; i < p->n_cigar; ++i) {
			int c = p->cigar[i]&0xf;
			if (!(opt->flag&MEM_F_SOFTCLIP) && !p->is_alt && (c == 3 || c == 4))
				c = which? 4 : 3; // use hard clipping for supplementary alignments
			kputw(p->cigar[i]>>4, str); kputc("MIDSH"[c], str);
		}
	} else kputc('*', str); // having a coordinate but unaligned (e.g. when copy_mate is true)
}

void mem_aln2sam(const mem_opt_t *opt, const bntseq_t *bns, kstring_t *str, bseq1_t *s, int n, const mem_aln_t *list, int which, const mem_aln_t *m_)
{
	int i, l_name;
	mem_aln_t ptmp = list[which], *p = &ptmp, mtmp, *m = 0; // make a copy of the alignment to convert

	if (m_) mtmp = *m_, m = &mtmp;
	// set flag
	p->flag |= m? 0x1 : 0; // is paired in sequencing
	p->flag |= p->rid < 0? 0x4 : 0; // is mapped
	p->flag |= m && m->rid < 0? 0x8 : 0; // is mate mapped
	if (p->rid < 0 && m && m->rid >= 0) // copy mate to alignment
		p->rid = m->rid, p->pos = m->pos, p->is_rev = m->is_rev, p->n_cigar = 0;
	if (m && m->rid < 0 && p->rid >= 0) // copy alignment to mate
		m->rid = p->rid, m->pos = p->pos, m->is_rev = p->is_rev, m->n_cigar = 0;
	p->flag |= p->is_rev? 0x10 : 0; // is on the reverse strand
	p->flag |= m && m->is_rev? 0x20 : 0; // is mate on the reverse strand

	// print up to CIGAR
	l_name = strlen(s->name);
	ks_resize(str, str->l + s->l_seq + l_name + (s->qual? s->l_seq : 0) + 20);
	kputsn(s->name, l_name, str); kputc('\t', str); // QNAME
	kputw((p->flag&0xffff) | (p->flag&0x10000? 0x100 : 0), str); kputc('\t', str); // FLAG
	if (p->rid >= 0) { // with coordinate
		kputs(bns->anns[p->rid].name, str); kputc('\t', str); // RNAME
		kputl(p->pos + 1, str); kputc('\t', str); // POS
		kputw(p->mapq, str); kputc('\t', str); // MAPQ
		add_cigar(opt, p, str, which);
	} else kputsn("*\t0\t0\t*", 7, str); // without coordinte
	kputc('\t', str);

	// print the mate position if applicable
	if (m && m->rid >= 0) {
		if (p->rid == m->rid) kputc('=', str);
		else kputs(bns->anns[m->rid].name, str);
		kputc('\t', str);
		kputl(m->pos + 1, str); kputc('\t', str);
		if (p->rid == m->rid) {
			int64_t p0 = p->pos + (p->is_rev? get_rlen(p->n_cigar, p->cigar) - 1 : 0);
			int64_t p1 = m->pos + (m->is_rev? get_rlen(m->n_cigar, m->cigar) - 1 : 0);
			if (m->n_cigar == 0 || p->n_cigar == 0) kputc('0', str);
			else kputl(-(p0 - p1 + (p0 > p1? 1 : p0 < p1? -1 : 0)), str);
		} else kputc('0', str);
	} else kputsn("*\t0\t0", 5, str);
	kputc('\t', str);

	// print SEQ and QUAL
	if (p->flag & 0x100) { // for secondary alignments, don't write SEQ and QUAL
		kputsn("*\t*", 3, str);
	} else if (!p->is_rev) { // the forward strand
		int i, qb = 0, qe = s->l_seq;
		if (p->n_cigar && which && !(opt->flag&MEM_F_SOFTCLIP) && !p->is_alt) { // have cigar && not the primary alignment && not softclip all
			if ((p->cigar[0]&0xf) == 4 || (p->cigar[0]&0xf) == 3) qb += p->cigar[0]>>4;
			if ((p->cigar[p->n_cigar-1]&0xf) == 4 || (p->cigar[p->n_cigar-1]&0xf) == 3) qe -= p->cigar[p->n_cigar-1]>>4;
		}
		ks_resize(str, str->l + (qe - qb) + 1);
		for (i = qb; i < qe; ++i) str->s[str->l++] = "ACGTN"[(int)s->seq[i]];
		kputc('\t', str);
		if (s->qual) { // printf qual
			ks_resize(str, str->l + (qe - qb) + 1);
			for (i = qb; i < qe; ++i) str->s[str->l++] = s->qual[i];
			str->s[str->l] = 0;
		} else kputc('*', str);
	} else { // the reverse strand
		int i, qb = 0, qe = s->l_seq;
		if (p->n_cigar && which && !(opt->flag&MEM_F_SOFTCLIP) && !p->is_alt) {
			if ((p->cigar[0]&0xf) == 4 || (p->cigar[0]&0xf) == 3) qe -= p->cigar[0]>>4;
			if ((p->cigar[p->n_cigar-1]&0xf) == 4 || (p->cigar[p->n_cigar-1]&0xf) == 3) qb += p->cigar[p->n_cigar-1]>>4;
		}
		ks_resize(str, str->l + (qe - qb) + 1);
		for (i = qe-1; i >= qb; --i) str->s[str->l++] = "TGCAN"[(int)s->seq[i]];
		kputc('\t', str);
		if (s->qual) { // printf qual
			ks_resize(str, str->l + (qe - qb) + 1);
			for (i = qe-1; i >= qb; --i) str->s[str->l++] = s->qual[i];
			str->s[str->l] = 0;
		} else kputc('*', str);
	}

	// print optional tags
	if (p->n_cigar) {
		kputsn("\tNM:i:", 6, str); kputw(p->NM, str);
		kputsn("\tMD:Z:", 6, str); kputs((char*)(p->cigar + p->n_cigar), str);
	}
	if (m && m->n_cigar) { kputsn("\tMC:Z:", 6, str); add_cigar(opt, m, str, which); }
	if (m) { kputsn("\tMQ:i:", 6, str); kputw(m->mapq, str);}
	if (p->score >= 0) { kputsn("\tAS:i:", 6, str); kputw(p->score, str); }
	if (p->sub >= 0) { kputsn("\tXS:i:", 6, str); kputw(p->sub, str); }
	if (bwa_rg_id[0]) { kputsn("\tRG:Z:", 6, str); kputs(bwa_rg_id, str); }
	if (!(p->flag & 0x100)) { // not multi-hit
		for (i = 0; i < n; ++i)
			if (i != which && !(list[i].flag&0x100)) break;
		if (i < n) { // there are other primary hits; output them
			kputsn("\tSA:Z:", 6, str);
			for (i = 0; i < n; ++i) {
				const mem_aln_t *r = &list[i];
				int k;
				if (i == which || (r->flag&0x100)) continue; // proceed if: 1) different from the current; 2) not shadowed multi hit
				kputs(bns->anns[r->rid].name, str); kputc(',', str);
				kputl(r->pos+1, str); kputc(',', str);
				kputc("+-"[r->is_rev], str); kputc(',', str);
				for (k = 0; k < r->n_cigar; ++k) {
					kputw(r->cigar[k]>>4, str); kputc("MIDSH"[r->cigar[k]&0xf], str);
				}
				kputc(',', str); kputw(r->mapq, str);
				kputc(',', str); kputw(r->NM, str);
				kputc(';', str);
			}
		}
		if (p->alt_sc > 0)
			ksprintf(str, "\tpa:f:%.3f", (double)p->score / p->alt_sc);
	}
	if (p->XA) {
		kputsn((opt->flag&MEM_F_XB)? "\tXB:Z:" : "\tXA:Z:", 6, str);
		kputs(p->XA, str);
	}
	if (s->comment) { kputc('\t', str); kputs(s->comment, str); }
	if ((opt->flag&MEM_F_REF_HDR) && p->rid >= 0 && bns->anns[p->rid].anno != 0 && bns->anns[p->rid].anno[0] != 0) {
		int tmp;
		kputsn("\tXR:Z:", 6, str);
		tmp = str->l;
		kputs(bns->anns[p->rid].anno, str);
		for (i = tmp; i < str->l; ++i) // replace TAB in the comment to SPACE
			if (str->s[i] == '\t') str->s[i] = ' ';
	}
	kputc('\n', str);
}

/************************
 * Integrated interface *
 ************************/

int mem_approx_mapq_se(const mem_opt_t *opt, const mem_alnreg_t *a)
{
	int mapq, l, sub = a->sub? a->sub : opt->min_seed_len * opt->a;
	double identity;
	sub = a->csub > sub? a->csub : sub;
	if (sub >= a->score) return 0;
	l = a->qe - a->qb > a->re - a->rb? a->qe - a->qb : a->re - a->rb;
	identity = 1. - (double)(l * opt->a - a->score) / (opt->a + opt->b) / l;
	if (a->score == 0) {
		mapq = 0;
	} else if (opt->mapQ_coef_len > 0) {
		double tmp;
		tmp = l < opt->mapQ_coef_len? 1. : opt->mapQ_coef_fac / log(l);
		tmp *= identity * identity;
		mapq = (int)(6.02 * (a->score - sub) / opt->a * tmp * tmp + .499);
	} else {
		mapq = (int)(MEM_MAPQ_COEF * (1. - (double)sub / a->score) * log(a->seedcov) + .499);
		mapq = identity < 0.95? (int)(mapq * identity * identity + .499) : mapq;
	}
	if (a->sub_n > 0) mapq -= (int)(4.343 * log(a->sub_n+1) + .499);
	if (mapq > 60) mapq = 60;
	if (mapq < 0) mapq = 0;
	mapq = (int)(mapq * (1. - a->frac_rep) + .499);
	return mapq;
}

void mem_reorder_primary5(int T, mem_alnreg_v *a)
{
	int k, n_pri = 0, left_st = INT_MAX, left_k = -1;
	mem_alnreg_t t;
	for (k = 0; k < a->n; ++k)
		if (a->a[k].secondary < 0 && !a->a[k].is_alt && a->a[k].score >= T) ++n_pri;
	if (n_pri <= 1) return; // only one alignment
	for (k = 0; k < a->n; ++k) {
		mem_alnreg_t *p = &a->a[k];
		if (p->secondary >= 0 || p->is_alt || p->score < T) continue;
		if (p->qb < left_st) left_st = p->qb, left_k = k;
	}
	assert(a->a[0].secondary < 0);
	if (left_k == 0) return; // no need to reorder
	t = a->a[0], a->a[0] = a->a[left_k], a->a[left_k] = t;
	for (k = 1; k < a->n; ++k) { // update secondary and secondary_all
		mem_alnreg_t *p = &a->a[k];
		if (p->secondary == 0) p->secondary = left_k;
		else if (p->secondary == left_k) p->secondary = 0;
		if (p->secondary_all == 0) p->secondary_all = left_k;
		else if (p->secondary_all == left_k) p->secondary_all = 0;
	}
}

// TODO (future plan): group hits into a uint64_t[] array. This will be cleaner and more flexible
void mem_reg2sam(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, bseq1_t *s, mem_alnreg_v *a, int extra_flag, const mem_aln_t *m)
{
	extern char **mem_gen_alt(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, mem_alnreg_v *a, int l_query, const char *query);
	kstring_t str;
	kvec_t(mem_aln_t) aa;
	int k, l;
	char **XA = 0;

	if (!(opt->flag & MEM_F_ALL))
		XA = mem_gen_alt(opt, bns, pac, a, s->l_seq, s->seq);
	kv_init(aa);
	str.l = str.m = 0; str.s = 0;
	for (k = l = 0; k < a->n; ++k) {
		mem_alnreg_t *p = &a->a[k];
		mem_aln_t *q;
		if (p->score < opt->T) continue;
		if (p->secondary >= 0 && (p->is_alt || !(opt->flag&MEM_F_ALL))) continue;
		if (p->secondary >= 0 && p->secondary < INT_MAX && p->score < a->a[p->secondary].score * opt->drop_ratio) continue;
		q = kv_pushp(mem_aln_t, aa);
		*q = mem_reg2aln(opt, bns, pac, s->l_seq, s->seq, p);
		assert(q->rid >= 0); // this should not happen with the new code
		q->XA = XA? XA[k] : 0;
		q->flag |= extra_flag; // flag secondary
		if (p->secondary >= 0) q->sub = -1; // don't output sub-optimal score
		if (l && p->secondary < 0) // if supplementary
			q->flag |= (opt->flag&MEM_F_NO_MULTI)? 0x10000 : 0x800;
		if (!(opt->flag & MEM_F_KEEP_SUPP_MAPQ) && l && !p->is_alt && q->mapq > aa.a[0].mapq)
			q->mapq = aa.a[0].mapq; // lower mapq for supplementary mappings, unless -5 or -q is applied
		++l;
	}
	if (aa.n == 0) { // no alignments good enough; then write an unaligned record
		mem_aln_t t;
		t = mem_reg2aln(opt, bns, pac, s->l_seq, s->seq, 0);
		t.flag |= extra_flag;
		mem_aln2sam(opt, bns, &str, s, 1, &t, 0, m);
	} else {
		for (k = 0; k < aa.n; ++k)
			mem_aln2sam(opt, bns, &str, s, aa.n, aa.a, k, m);
		for (k = 0; k < aa.n; ++k) free(aa.a[k].cigar);
		free(aa.a);
	}
	s->sam = str.s;
	if (XA) {
		for (k = 0; k < a->n; ++k) free(XA[k]);
		free(XA);
	}
}

mem_alnreg_v mem_align1_core(const mem_opt_t *opt, const bwt_t *bwt, const bntseq_t *bns, const uint8_t *pac, int l_seq, char *seq, void *buf)
{
	int i;
	mem_chain_v chn;
	mem_alnreg_v regs;

	for (i = 0; i < l_seq; ++i) // convert to 2-bit encoding if we have not done so
		seq[i] = seq[i] < 4? seq[i] : nst_nt4_table[(int)seq[i]];

	chn = mem_chain(opt, bwt, bns, l_seq, (uint8_t*)seq, buf);
	chn.n = mem_chain_flt(opt, chn.n, chn.a);
	mem_flt_chained_seeds(opt, bns, pac, l_seq, (uint8_t*)seq, chn.n, chn.a);
	if (bwa_verbose >= 4) mem_print_chain(bns, &chn);

	kv_init(regs);
	for (i = 0; i < chn.n; ++i) {
		mem_chain_t *p = &chn.a[i];
		if (bwa_verbose >= 4) err_printf("* ---> Processing chain(%d) <---\n", i);
		mem_chain2aln(opt, bns, pac, l_seq, (uint8_t*)seq, p, &regs);
		free(chn.a[i].seeds);
	}
	free(chn.a);
	regs.n = mem_sort_dedup_patch(opt, bns, pac, (uint8_t*)seq, regs.n, regs.a);
	if (bwa_verbose >= 4) {
		err_printf("* %ld chains remain after removing duplicated chains\n", regs.n);
		for (i = 0; i < regs.n; ++i) {
			mem_alnreg_t *p = &regs.a[i];
			printf("** %d, [%d,%d) <=> [%ld,%ld)\n", p->score, p->qb, p->qe, (long)p->rb, (long)p->re);
		}
	}
	for (i = 0; i < regs.n; ++i) {
		mem_alnreg_t *p = &regs.a[i];
		if (p->rid >= 0 && bns->anns[p->rid].is_alt)
			p->is_alt = 1;
	}
	return regs;
}

mem_aln_t mem_reg2aln(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, int l_query, const char *query_, const mem_alnreg_t *ar)
{
	mem_aln_t a;
	int i, w2, tmp, qb, qe, NM, score, is_rev, last_sc = -(1<<30), l_MD;
	int64_t pos, rb, re;
	uint8_t *query;

	memset(&a, 0, sizeof(mem_aln_t));
	if (ar == 0 || ar->rb < 0 || ar->re < 0) { // generate an unmapped record
		a.rid = -1; a.pos = -1; a.flag |= 0x4;
		return a;
	}
	qb = ar->qb, qe = ar->qe;
	rb = ar->rb, re = ar->re;
	query = malloc(l_query);
	for (i = 0; i < l_query; ++i) // convert to the nt4 encoding
		query[i] = query_[i] < 5? query_[i] : nst_nt4_table[(int)query_[i]];
	a.mapq = ar->secondary < 0? mem_approx_mapq_se(opt, ar) : 0;
	if (ar->secondary >= 0) a.flag |= 0x100; // secondary alignment
	tmp = infer_bw(qe - qb, re - rb, ar->truesc, opt->a, opt->o_del, opt->e_del);
	w2  = infer_bw(qe - qb, re - rb, ar->truesc, opt->a, opt->o_ins, opt->e_ins);
	w2 = w2 > tmp? w2 : tmp;
	if (bwa_verbose >= 4) printf("* Band width: inferred=%d, cmd_opt=%d, alnreg=%d\n", w2, opt->w, ar->w);
	if (w2 > opt->w) w2 = w2 < ar->w? w2 : ar->w;
	i = 0; a.cigar = 0;
	do {
		free(a.cigar);
		w2 = w2 < opt->w<<2? w2 : opt->w<<2;
		a.cigar = bwa_gen_cigar2(opt->mat, opt->o_del, opt->e_del, opt->o_ins, opt->e_ins, w2, bns->l_pac, pac, qe - qb, (uint8_t*)&query[qb], rb, re, &score, &a.n_cigar, &NM);
		if (bwa_verbose >= 4) printf("* Final alignment: w2=%d, global_sc=%d, local_sc=%d\n", w2, score, ar->truesc);
		if (score == last_sc || w2 == opt->w<<2) break; // it is possible that global alignment and local alignment give different scores
		last_sc = score;
		w2 <<= 1;
	} while (++i < 3 && score < ar->truesc - opt->a);
	l_MD = strlen((char*)(a.cigar + a.n_cigar)) + 1;
	a.NM = NM;
	pos = bns_depos(bns, rb < bns->l_pac? rb : re - 1, &is_rev);
	a.is_rev = is_rev;
	if (a.n_cigar > 0) { // squeeze out leading or trailing deletions
		if ((a.cigar[0]&0xf) == 2) {
			pos += a.cigar[0]>>4;
			--a.n_cigar;
			memmove(a.cigar, a.cigar + 1, a.n_cigar * 4 + l_MD);
		} else if ((a.cigar[a.n_cigar-1]&0xf) == 2) {
			--a.n_cigar;
			memmove(a.cigar + a.n_cigar, a.cigar + a.n_cigar + 1, l_MD); // MD needs to be moved accordingly
		}
	}
	if (qb != 0 || qe != l_query) { // add clipping to CIGAR
		int clip5, clip3;
		clip5 = is_rev? l_query - qe : qb;
		clip3 = is_rev? qb : l_query - qe;
		a.cigar = realloc(a.cigar, 4 * (a.n_cigar + 2) + l_MD);
		if (clip5) {
			memmove(a.cigar+1, a.cigar, a.n_cigar * 4 + l_MD); // make room for 5'-end clipping
			a.cigar[0] = clip5<<4 | 3;
			++a.n_cigar;
		}
		if (clip3) {
			memmove(a.cigar + a.n_cigar + 1, a.cigar + a.n_cigar, l_MD); // make room for 3'-end clipping
			a.cigar[a.n_cigar++] = clip3<<4 | 3;
		}
	}
	a.rid = bns_pos2rid(bns, pos);
	assert(a.rid == ar->rid);
	a.pos = pos - bns->anns[a.rid].offset;
	a.score = ar->score; a.sub = ar->sub > ar->csub? ar->sub : ar->csub;
	a.is_alt = ar->is_alt; a.alt_sc = ar->alt_sc;
	free(query);
	return a;
}

typedef struct {
	const mem_opt_t *opt;
	const bwt_t *bwt;
	const bntseq_t *bns;
	const uint8_t *pac;
	const mem_pestat_t *pes;
	smem_aux_t **aux;
	bseq1_t *seqs;
	mem_alnreg_v *regs;
	int64_t n_processed;
	int packed_sam;
} worker_t;

static void worker1(void *data, int i, int tid)
{
	worker_t *w = (worker_t*)data;
	if (!(w->opt->flag&MEM_F_PE)) {
		if (bwa_verbose >= 4) printf("=====> Processing read '%s' <=====\n", w->seqs[i].name);
		w->regs[i] = mem_align1_core(w->opt, w->bwt, w->bns, w->pac, w->seqs[i].l_seq, w->seqs[i].seq, w->aux[tid]);
	} else {
		if (bwa_verbose >= 4) printf("=====> Processing read '%s'/1 <=====\n", w->seqs[i<<1|0].name);
		w->regs[i<<1|0] = mem_align1_core(w->opt, w->bwt, w->bns, w->pac, w->seqs[i<<1|0].l_seq, w->seqs[i<<1|0].seq, w->aux[tid]);
		if (bwa_verbose >= 4) printf("=====> Processing read '%s'/2 <=====\n", w->seqs[i<<1|1].name);
		w->regs[i<<1|1] = mem_align1_core(w->opt, w->bwt, w->bns, w->pac, w->seqs[i<<1|1].l_seq, w->seqs[i<<1|1].seq, w->aux[tid]);
	}
}

static void worker2(void *data, int i, int tid)
{
    extern int mem_sam_pe(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, const mem_pestat_t pes[4], uint64_t id, bseq1_t s[2], mem_alnreg_v a[2]);
    extern void mem_reg2ovlp(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, bseq1_t *s, mem_alnreg_v *a);
    worker_t *w = (worker_t*)data;
    if (!(w->opt->flag&MEM_F_PE)) {
        if (bwa_verbose >= 4) printf("=====> Finalizing read '%s' <=====\n", w->seqs[i].name);
        mem_mark_primary_se(w->opt, w->regs[i].n, w->regs[i].a, w->n_processed + i);
        if (w->opt->flag & MEM_F_PRIMARY5) mem_reorder_primary5(w->opt->T, &w->regs[i]);
        mem_reg2sam(w->opt, w->bns, w->pac, &w->seqs[i], &w->regs[i], 0, 0);
        free(w->regs[i].a);
    } else {
        if (bwa_verbose >= 4) printf("=====> Finalizing read pair '%s' <=====\n", w->seqs[i<<1|0].name);
        mem_sam_pe(w->opt, w->bns, w->pac, w->pes, (w->n_processed>>1) + i, &w->seqs[i<<1], &w->regs[i<<1]);
        free(w->regs[i<<1|0].a); free(w->regs[i<<1|1].a);
    }
}


extern void SLAVE_FUN(cpe_format_pre_cross());
extern void SLAVE_FUN(cpe_format_pre());


extern void SLAVE_FUN(worker12_s_pre_fast_cross());
extern void SLAVE_FUN(worker12_s_fast_cross());

extern void SLAVE_FUN(worker12_s_pre_fast());
extern void SLAVE_FUN(worker12_s_fast());

extern void SLAVE_FUN(worker1_s_pre_fast_cross());
extern void SLAVE_FUN(worker1_s_fast_cross());
extern void SLAVE_FUN(worker2_s_pre_fast_cross());
extern void SLAVE_FUN(worker2_s_fast_cross());

extern void SLAVE_FUN(worker1_s_pre_fast());
extern void SLAVE_FUN(worker1_s_fast());
extern void SLAVE_FUN(worker2_s_pre_fast());
extern void SLAVE_FUN(worker2_s_fast());

extern void SLAVE_FUN(pass_para());

extern void SLAVE_FUN(copy_priv_segment());
extern void SLAVE_FUN(change_priv_segment());
extern void SLAVE_FUN(swbwa_cross_dispatch());
#if SWBWA_ENABLE_CODEC
extern void SLAVE_FUN(swbwa_codec_cross());
extern void SLAVE_FUN(swbwa_codec());

static pthread_mutex_t swbwa_cpe_runtime_mutex = PTHREAD_MUTEX_INITIALIZER;
static double swbwa_alignment_runtime_wait_s;

void swbwa_cpe_runtime_lock(void)
{
    int error = pthread_mutex_lock(&swbwa_cpe_runtime_mutex);
    if (error != 0)
        err_fatal(__func__, "failed to lock CPE runtime: %s", strerror(error));
}

void swbwa_cpe_runtime_unlock(void)
{
    int error = pthread_mutex_unlock(&swbwa_cpe_runtime_mutex);
    if (error != 0)
        err_fatal(__func__, "failed to unlock CPE runtime: %s", strerror(error));
}

double swbwa_alignment_runtime_wait_seconds(void)
{
    double seconds;
    swbwa_cpe_runtime_lock();
    seconds = swbwa_alignment_runtime_wait_s;
    swbwa_cpe_runtime_unlock();
    return seconds;
}
#endif

static swbwa_cpe_task_t *swbwa_shared_params;

unsigned long swbwa_cpe_text_start = SWBWA_CPE_TEXT_START_ADDRESS;
unsigned long swbwa_cpe_text_size = SWBWA_CPE_TEXT_SEGMENT_BYTES;
unsigned long swbwa_cpe_data_start = SWBWA_CPE_DATA_START_ADDRESS;
unsigned long swbwa_cpe_data_size = SWBWA_CPE_DATA_SEGMENT_BYTES;

__uncached volatile int swbwa_cpe_completion_flags[SWBWA_CPE_COUNT];
__uncached swbwa_cross_command_t swbwa_cross_command;
static long swbwa_cross_dispatch_entry;
__uncached volatile long
    swbwa_cpe_error_info[SWBWA_CPE_COUNT * SWBWA_CPE_ERROR_WORDS]
        __attribute__((aligned(64)));

static const char *swbwa_cpe_error_text(long code)
{
    switch (code) {
    case SWBWA_CPE_ERR_POOL_EXHAUSTED:
        return "CPE pool exhausted (requested, available, high water)";
    case SWBWA_CPE_ERR_POOL_TREE_LIMIT:
        return "CPE pool size-class tree limit (class, tree count, -)";
    case SWBWA_CPE_ERR_POOL_SIZE_OVERFLOW:
        return "CPE pool allocation size overflow (nmemb, size, -)";
    case SWBWA_CPE_ERR_POOL_BAD_POOL:
        return "CPE pool not initialised (size, -, -)";
    case SWBWA_CPE_ERR_POOL_DOUBLE_FREE:
        return "CPE pool double free or corrupt block (class, tree, segment)";
    case SWBWA_CPE_ERR_ALLOC_FAILED:
        return "CPE allocation returned NULL (bytes, line, -)";
    case SWBWA_CPE_ERR_FORMAT_TOO_MANY_READS:
        return "too many reads in one CPE formatting batch (reads, limit, -)";
    case SWBWA_CPE_ERR_FORMAT_BUFFER_FULL:
        return "CPE FASTQ formatting buffer exhausted (position, size, length)";
    case SWBWA_CPE_ERR_FASTQ_TRUNCATED:
        return "invalid or truncated FASTQ record (position, size, -)";
    case SWBWA_CPE_ERR_FASTQ_COUNT_MISMATCH:
        return "inconsistent FASTQ partition record count (parsed, counted, -)";
    case SWBWA_CPE_ERR_FASTQ_PAIR_SHORT:
        return "paired FASTQ input ended before read 1 (position, size, -)";
    case SWBWA_CPE_ERR_ASSERT:
        return "assertion failed (line, file, expression)";
    case SWBWA_CPE_ERR_FETCH_SEQ:
        return "bns_fetch_seq mismatch (beg, end, len)";
    case SWBWA_CPE_ERR_LDM_EXHAUSTED:
        return "LDM allocation failed (bytes, outstanding, site)";
    case SWBWA_CPE_ERR_LDM_ALLOC_STATE:
        return "LDM allocator ownership/lifetime violation (state, detail, site)";
    default:
        return "unknown CPE failure";
    }
}

/*
 * The cross segment is ordinary host memory, so string pointers a CPE reports
 * can be dereferenced here once they are known to fall inside it.
 */
static const char *swbwa_cross_base;
static size_t swbwa_cross_bytes;

static const char *swbwa_cpe_string(long address)
{
    const char *p = (const char *)(unsigned long)address;
    uintptr_t value = (uintptr_t)p, base = (uintptr_t)swbwa_cross_base;
    size_t i, remaining;

    if (swbwa_cross_base == NULL || value < base ||
        value - base >= swbwa_cross_bytes)
        return NULL;
    remaining = swbwa_cross_bytes - (value - base);
    for (i = 0; i < 256 && i < remaining; i++)
        if (p[i] == '\0') return p;
    return NULL;
}

static void swbwa_cpe_check_error(void)
{
    volatile long *slot = NULL;
    long code;
    const char *file, *expr;

    for (int i = 0; i < SWBWA_CPE_COUNT; ++i) {
        volatile long *candidate = swbwa_cpe_error_info +
                                   i * SWBWA_CPE_ERROR_WORDS;
        if (candidate[0] != SWBWA_CPE_ERR_NONE) {
            slot = candidate;
            break;
        }
    }
    if (slot == NULL) return;
    asm volatile("memb\n\t" ::: "memory");
    code = slot[0];
    if (code == SWBWA_CPE_ERR_REF_INTERVAL) {
        const worker_t *w = swbwa_shared_params->worker_data;
        err_fatal("swbwa_cpe",
                  "rank=%d CPE=%ld bns_fetch_seq invalid interval: beg=%ld mid=%ld end=%ld "
                  "n_processed=%lld items=%ld task_first=%ld l_pac_mpe=%lld l_pac_cpe=%ld caller=0x%lx",
                  swbwa_mpi_rank(), slot[1], slot[2], slot[3], slot[4],
                  (long long)w->n_processed, swbwa_shared_params->work_item_count,
                  slot[5], (long long)w->bns->l_pac, slot[6], (unsigned long)slot[7]);
    }
    if (code == SWBWA_CPE_ERR_ASSERT) {
        file = swbwa_cpe_string(slot[3]);
        expr = swbwa_cpe_string(slot[4]);
        err_fatal("swbwa_cpe",
                  "rank=%d CPE %ld assertion failed: %s:%ld: \"%s\" (file=0x%lx expr=0x%lx)",
                  swbwa_mpi_rank(), slot[1], file != NULL ? file : "<unknown>",
                  slot[2], expr != NULL ? expr : "<unknown>",
                  (unsigned long)slot[3], (unsigned long)slot[4]);
    }
    err_fatal("swbwa_cpe", "CPE %ld failed: %s: code=%ld a=%ld b=%ld c=%ld",
              slot[1], swbwa_cpe_error_text(code), code,
              slot[2], slot[3], slot[4]);
}

enum swbwa_cpe_progress_phase {
    SWBWA_CPE_PROGRESS_FORMAT,
    SWBWA_CPE_PROGRESS_ALIGN,
    SWBWA_CPE_PROGRESS_SAM,
#if SWBWA_ENABLE_CODEC
    SWBWA_CPE_PROGRESS_CODEC,
#endif
    SWBWA_CPE_PROGRESS_PHASE_COUNT
};

typedef struct {
    uint64_t runs;
    uint64_t probe_calls;
    uint64_t completion_probe_runs;
    uint64_t probes_over_1ms;
    uint64_t probes_over_10ms;
    uint64_t probes_over_100ms;
    uint64_t probes_over_1s;
    double probe_seconds;
    double probe_max_seconds;
    double completion_probe_seconds;
    double completion_probe_max_seconds;
} swbwa_cpe_progress_phase_stats_t;

typedef struct {
    int enabled;
    swbwa_cpe_progress_phase_stats_t phase[SWBWA_CPE_PROGRESS_PHASE_COUNT];
} swbwa_cpe_progress_debug_t;

static swbwa_cpe_progress_debug_t swbwa_cpe_progress_debug;

static double swbwa_cpe_progress_now(void)
{
    struct timespec now;

    if (clock_gettime(CLOCK_MONOTONIC, &now) != 0) return 0.0;
    return (double)now.tv_sec + (double)now.tv_nsec * 1.0e-9;
}

#if SWBWA_USE_MPI
static void swbwa_cpe_progress_pause(void)
{
    struct timespec deadline;

    if (clock_gettime(CLOCK_MONOTONIC, &deadline) != 0) return;
    deadline.tv_nsec += 1000000;
    if (deadline.tv_nsec >= 1000000000) {
        ++deadline.tv_sec;
        deadline.tv_nsec -= 1000000000;
    }

    while (swbwa_cpe_completion_flags[0] == 0) {
        int result = clock_nanosleep(
            CLOCK_MONOTONIC, TIMER_ABSTIME, &deadline, NULL);

        if (result != EINTR) return;
    }
}
#endif

static void swbwa_cpe_progress_add(
    swbwa_cpe_progress_phase_stats_t *total,
    const swbwa_cpe_progress_phase_stats_t *part)
{
    total->runs += part->runs;
    total->probe_calls += part->probe_calls;
    total->completion_probe_runs += part->completion_probe_runs;
    total->probes_over_1ms += part->probes_over_1ms;
    total->probes_over_10ms += part->probes_over_10ms;
    total->probes_over_100ms += part->probes_over_100ms;
    total->probes_over_1s += part->probes_over_1s;
    total->probe_seconds += part->probe_seconds;
    total->completion_probe_seconds += part->completion_probe_seconds;
    if (part->probe_max_seconds > total->probe_max_seconds)
        total->probe_max_seconds = part->probe_max_seconds;
    if (part->completion_probe_max_seconds >
        total->completion_probe_max_seconds)
        total->completion_probe_max_seconds =
            part->completion_probe_max_seconds;
}

void swbwa_cpe_progress_debug_enable(int enabled)
{
    memset(&swbwa_cpe_progress_debug, 0,
           sizeof(swbwa_cpe_progress_debug));
#if SWBWA_USE_MPI
    swbwa_cpe_progress_debug.enabled = enabled != 0;
#else
    (void)enabled;
#endif
}

static void swbwa_cpe_progress_print_row(
    const char *label, const swbwa_cpe_progress_phase_stats_t *stats)
{
    double average_us = stats->probe_calls > 0
                      ? stats->probe_seconds * 1.0e6 / stats->probe_calls
                      : 0.0;

    fprintf(stderr,
            "    %-25s %6" PRIu64 " %10" PRIu64
            " %10.3f %10.3f %9.3f"
            " %7" PRIu64 " %8" PRIu64 " %9" PRIu64 " %7" PRIu64
            " %10" PRIu64 "\n",
            label, stats->runs, stats->probe_calls,
            stats->probe_seconds, average_us,
            stats->probe_max_seconds,
            stats->probes_over_1ms,
            stats->probes_over_10ms,
            stats->probes_over_100ms,
            stats->probes_over_1s,
            stats->completion_probe_runs);
}

static void swbwa_cpe_progress_debug_report_body(void)
{
    static const char *phase_names[SWBWA_CPE_PROGRESS_PHASE_COUNT] = {
        "FASTQ formatting",
        "alignment and SAM length",
        "SAM record generation",
#if SWBWA_ENABLE_CODEC
        "gzip codec"
#endif
    };
    swbwa_cpe_progress_phase_stats_t total;
    int phase;

    memset(&total, 0, sizeof(total));
    for (phase = 0; phase < SWBWA_CPE_PROGRESS_PHASE_COUNT; ++phase)
        swbwa_cpe_progress_add(&total,
                               &swbwa_cpe_progress_debug.phase[phase]);

    fprintf(stderr,
            "\n"
            "================ SWBWA CPE/MPI Progress Debug ================\n"
            "  MPI rank: %06d / %06d\n"
            "\n"
            "    phase                      waits     probes"
            "   total(s)    avg(us)    max(s)"
            "   >=1ms   >=10ms   >=100ms    >=1s  completed\n",
            swbwa_mpi_rank(), swbwa_mpi_size());
    for (phase = 0; phase < SWBWA_CPE_PROGRESS_PHASE_COUNT; ++phase) {
        const swbwa_cpe_progress_phase_stats_t *stats =
            &swbwa_cpe_progress_debug.phase[phase];

        swbwa_cpe_progress_print_row(phase_names[phase], stats);
    }
    swbwa_cpe_progress_print_row("all CPE phases", &total);
    fprintf(stderr,
            "\n"
            "  Probes marked 'completed' returned with the CPE completion\n"
            "  flag set. Their full call duration bounds the possible delay.\n"
            "    completion-observing probe total             %10.6f s\n"
            "    slowest completion-observing probe           %10.6f s\n",
            total.completion_probe_seconds,
            total.completion_probe_max_seconds);
    fprintf(stderr,
            "==============================================================\n"
            "\n");
}

void swbwa_cpe_progress_debug_report(void)
{
#if SWBWA_USE_MPI
    if (!swbwa_cpe_progress_debug.enabled) return;
    swbwa_mpi_print_rank_ordered(
        swbwa_cpe_progress_debug_report_body);
#endif
}

static void swbwa_cpe_run_with_mpi_progress(void *entry,
                                             swbwa_cpe_task_t *params,
                                             enum swbwa_cpe_progress_phase phase)
{
#if SWBWA_USE_MPI
    swbwa_cpe_progress_phase_stats_t *stats = NULL;
    int use_progress_thread = swbwa_mpi_progress_thread_active();
    unsigned polls = 0;

    if (swbwa_cpe_progress_debug.enabled)
        stats = &swbwa_cpe_progress_debug.phase[phase];
    swbwa_cpe_completion_flags[0] = 0;
    params->completion_flags = swbwa_cpe_completion_flags;
    params->error_info = phase == SWBWA_CPE_PROGRESS_ALIGN ? swbwa_cpe_error_info : NULL;
    asm volatile("memb\n\t" ::: "memory");

    swbwa_cpe_spawn(entry, params);
    while (swbwa_cpe_completion_flags[0] == 0) {
        double probe_start = 0.0;
        double probe_seconds = 0.0;

        /* A failed worker cannot reach the final array barrier. Report it
         * from the owner instead of waiting indefinitely for completion. */
        if (params->error_info && (++polls & 15u) == 0)
            swbwa_cpe_check_error();
        if (use_progress_thread) {
            swbwa_cpe_progress_pause();
            continue;
        }
        if (stats != NULL) probe_start = swbwa_cpe_progress_now();
        if (swbwa_mpi_progress() != 0)
            swbwa_mpi_abort("MPI_Iprobe failed while a CPE kernel was running");
        if (stats != NULL) {
            probe_seconds = swbwa_cpe_progress_now() - probe_start;
            ++stats->probe_calls;
            stats->probe_seconds += probe_seconds;
            if (probe_seconds > stats->probe_max_seconds)
                stats->probe_max_seconds = probe_seconds;
            if (probe_seconds >= 0.001) ++stats->probes_over_1ms;
            if (probe_seconds >= 0.010) ++stats->probes_over_10ms;
            if (probe_seconds >= 0.100) ++stats->probes_over_100ms;
            if (probe_seconds >= 1.000) ++stats->probes_over_1s;
            if (swbwa_cpe_completion_flags[0] != 0) {
                ++stats->completion_probe_runs;
                stats->completion_probe_seconds += probe_seconds;
                if (probe_seconds > stats->completion_probe_max_seconds)
                    stats->completion_probe_max_seconds = probe_seconds;
            }
        }
        /* Reuse one absolute deadline across EINTR retries. */
        if (swbwa_cpe_completion_flags[0] == 0)
            swbwa_cpe_progress_pause();
    }
    swbwa_cpe_join();
    if (stats != NULL) ++stats->runs;
#else
    (void)phase;
    swbwa_cpe_run(entry, params);
#endif
}

static void *checked_malloc_array(size_t count, size_t size, const char *name)
{
    void *p;
    size_t bytes;
    if (size != 0 && count > SIZE_MAX / size)
        err_fatal(__func__, "allocation for %s is too large", name);
    bytes = count * size;
    if (bytes == 0)
        return NULL;
    p = malloc(bytes);
    if (p == NULL)
        err_fatal(__func__, "failed to allocate %s", name);
    return p;
}

static void checked_free_array(void *p)
{
    if (p == NULL) return;
    free(p);
}

typedef struct {
    short *got_content;
    unsigned long got_count;
    unsigned long *tls_relocations;
    unsigned long tls_count;
} cpe_relocation_t;

static void load_cpe_relocation(cpe_relocation_t *reloc)
{
    FILE *fp;

    memset(reloc, 0, sizeof(*reloc));

    fp = xopen("data.bin", "rb");
    err_fread_noeof(&reloc->got_count, sizeof(reloc->got_count), 1, fp);
    reloc->got_content = checked_malloc_array(reloc->got_count, sizeof(*reloc->got_content), "GOT relocation table");
    err_fread_noeof(reloc->got_content, sizeof(*reloc->got_content), reloc->got_count, fp);
    err_fclose(fp);

    fp = xopen("data.bin2", "rb");
    err_fread_noeof(&reloc->tls_count, sizeof(reloc->tls_count), 1, fp);
    reloc->tls_relocations = checked_malloc_array(reloc->tls_count, sizeof(*reloc->tls_relocations), "TLS relocation table");
    err_fread_noeof(reloc->tls_relocations, sizeof(*reloc->tls_relocations), reloc->tls_count, fp);
    err_fclose(fp);
}

static void cpe_relocation_destroy(cpe_relocation_t *reloc)
{
    /* TLS relocations remain live for the lifetime of the CPE runtime. */
    checked_free_array(reloc->got_content);
    reloc->got_content = NULL;
    reloc->got_count = 0;
}

static void worker_init(worker_t *w, const mem_opt_t *opt, const bwt_t *bwt, const bntseq_t *bns,
                        const uint8_t *pac, int64_t n_processed, int n, bseq1_t *seqs,
                        const mem_pestat_t *pes)
{
    memset(w, 0, sizeof(*w));
    w->regs = checked_malloc_array(n, sizeof(*w->regs), "alignment region vectors");
    w->aux = checked_malloc_array(SWBWA_CPE_COUNT, sizeof(*w->aux), "SMEM auxiliary buffers");
    memset(w->aux, 0, SWBWA_CPE_COUNT * sizeof(*w->aux));
    w->opt = opt;
    w->bwt = bwt;
    w->bns = bns;
    w->pac = pac;
    w->seqs = seqs;
    w->n_processed = n_processed;
    w->pes = pes;
}

static void worker_destroy(worker_t *w)
{
    checked_free_array(w->regs);
    checked_free_array(w->aux);
    w->regs = NULL;
    w->aux = NULL;
}

static void *swbwa_allocate_private_segment_copies(void)
{
    asm volatile("memb\n\t":::);
    unsigned long len = SWBWA_CPE_CSR_COPY_BYTES * SWBWA_CPE_COUNT;
    unsigned long len_ = len + (1ul << 20);
    void *dest_ = malloc(len_);
    if (dest_ == NULL)
        err_fatal(__func__, "failed to allocate CPE CSR copy buffer: bytes=%lu", len_);
    void *dest = (void*)(((unsigned long)dest_ + 4095) & (~4095ul));
    return dest;
}

static void *swbwa_allocate_cross_segments(void)
{
    asm volatile("memb\n\t":::);
    unsigned long len = swbwa_cpe_data_start + swbwa_cpe_data_size - swbwa_cpe_text_start;
    if (len > SIZE_MAX - (SWBWA_CROSS_PC_BYTES - 1))
        err_fatal(__func__, "CPE segment allocation size overflow");
    unsigned long len_ = len + (1ul << 20);
    void *dest_ = malloc(len_);
    if (dest_ == NULL)
        err_fatal(__func__, "failed to allocate CPE text segment buffer: bytes=%lu", len_);
    void *dest = (void*)(((unsigned long)dest_ + 4095) & (~4095ul));
    /* The HADA client changes heap placement. Preserve all linked short-PC
     * bits for both backends in this build, even when the text itself fits. */
    if (SWBWA_ENABLE_HADA || !swbwa_cross_text_fits((uintptr_t)dest, swbwa_cpe_text_size)) {
        void *aligned = malloc(len + SWBWA_CROSS_PC_BYTES - 1);
        if (aligned == NULL)
            err_fatal(__func__, "failed to allocate aligned CPE text segment buffer");
        /* A short-PC call can wrap across its instruction-address window. Preserve
         * linked low address bits in the fallback; keep normal heaps unchanged. */
        dest = (void *)((uintptr_t)aligned + swbwa_cross_relocation_padding(
            (uintptr_t)aligned, swbwa_cpe_text_start));
        if (bwa_verbose >= 4)
            fprintf(stderr, "[cross-layout] adjusted text placement: old=%p new=%p bytes=%lu\n",
                    (void*)(((unsigned long)dest_ + 4095) & (~4095ul)), dest, swbwa_cpe_text_size);
        free(dest_);
    }
    return dest;
}

static void swbwa_copy_segments(void *dest)
{
    asm volatile("memb\n\t":::);
    unsigned long dist = swbwa_cpe_data_start - swbwa_cpe_text_start;
    char *dest_bytes = (char*)dest;
    memcpy(dest_bytes, (void*)swbwa_cpe_text_start, swbwa_cpe_text_size);
    memcpy(dest_bytes + dist, (void*)swbwa_cpe_data_start, swbwa_cpe_data_size);
}

static void swbwa_relocate_got(unsigned long gp, unsigned long old_segments,
                               unsigned long new_segments, short *got_content,
                               unsigned long change_size)
{
    for(unsigned long i = 0; i < change_size; ++i) {
        short disp = got_content[i];

        unsigned long *addr0 = (unsigned long*)(gp + disp);
        unsigned long *addr1 = (unsigned long*)(gp - old_segments + new_segments + disp);

        unsigned long content0 = *addr0;
        assert(content0 == *addr1);

        if(content0 >= 0x500000000000)
            continue;

        unsigned long content1 = content0 - old_segments + new_segments;
        *addr1 = content1;

    }
    asm volatile("memb\n\t":::);
}

static void swbwa_enable_cross_execution(void)
{
    for(long spaid = 0; spaid < SWBWA_CG_COUNT; ++spaid) {
        for(long speid = 0; speid < 64; ++speid) {
            long d_IOADDR_SLB_SPC_BASE = 0x800040004000 + (spaid << 40) + ((speid & 6) << 24) + ((speid & 0x30) << 7);

            long d_IOADDR = d_IOADDR_SLB_SPC_BASE + 0x600;
            long d_IO_ADDR_hi = d_IOADDR + 0x80;

            long *phi = (long*)d_IO_ADDR_hi;

            long hi = *phi;

            hi |= (7ul << 32);
            *phi = hi;
        }
    }

    asm volatile("memb\n\t":::);
}



static void swbwa_cross_run(long fun_addr)
{
    static int dispatcher_started;
    unsigned long polls = 0;
    double last_report = GetTime();

    if (bwa_verbose >= 4) fprintf(stderr, "start swbwa_cross_run 0x%lx\n", (unsigned long)fun_addr);
    for(int i = 0; i < SWBWA_CPE_COUNT; i++) {
        swbwa_cpe_completion_flags[i] = 0;
        swbwa_cross_command.stack_pointer[i] = 0;
        swbwa_cpe_error_info[i * SWBWA_CPE_ERROR_WORDS] = SWBWA_CPE_ERR_NONE;
    }
    asm volatile("memb\n\t" ::: "memory");

    swbwa_cross_command.entry = (unsigned long)fun_addr;
    asm volatile("memb\n\t" ::: "memory");
    ++swbwa_cross_command.sequence;
    asm volatile("memb\n\t" ::: "memory");

    /* Redirect PC only on initial entry. Repeated redirection used to abandon
     * live C stack frames, consuming more LDM stack on every batch. */
    if (!dispatcher_started) {
        for(long cg_id = 0; cg_id < SWBWA_CG_COUNT; cg_id++) {
            for(long cpe_id = 0; cpe_id < 64; cpe_id++) {
                *((long*)(0x800000008100 + (cg_id << 40ll) + (cpe_id << 24ll))) = 3;
            }
        }
        for(long cg_id = 0; cg_id < SWBWA_CG_COUNT; cg_id++) {
            for(long cpe_id = 0; cpe_id < 64; cpe_id++) {
                *((long*)(0x800000008000 + (cg_id << 40ll) + (cpe_id << 24ll))) = swbwa_cross_dispatch_entry;
            }
        }
        for(long cg_id = 0; cg_id < SWBWA_CG_COUNT; cg_id++) {
            for(long cpe_id = 0; cpe_id < 64; cpe_id++) {
                *((long*)(0x800000008100 + (cg_id << 40ll) + (cpe_id << 24ll))) = 0;
            }
        }
        asm volatile("memb\n\t" ::: "memory");
        dispatcher_started = 1;
    }

    while(1) {
        int sum = 0;
        for(int i = 0; i < SWBWA_CPE_COUNT; i++)
            sum += swbwa_cpe_completion_flags[i];
        if(sum == SWBWA_CPE_COUNT) break;
        /* A failing CPE stops synchronising, so its peers never reach their
         * completion flag. Poll the error channel or this loop never ends. */
        swbwa_cpe_check_error();
        if (bwa_verbose >= 4 && ++polls % 1024 == 0) {
            double now = GetTime();
            if (now - last_report >= 30.0) {
                int returned = 0;
                for (int i = 0; i < SWBWA_CPE_COUNT; ++i)
                    returned += swbwa_cross_command.stack_pointer[i] != 0;
                fprintf(stderr, "[cross-wait] task=%lu completed=%d/%d returned=%d\n",
                        swbwa_cross_command.sequence, sum, SWBWA_CPE_COUNT, returned);
                last_report = now;
            }
        }
        usleep(100);
    }
    swbwa_cpe_check_error();
    asm volatile("memb\n\t" ::: "memory");
    if (bwa_verbose >= 4) {
        unsigned long low = swbwa_cross_command.stack_pointer[0];
        unsigned long high = low;
        int i;

        for (i = 1; i < SWBWA_CPE_COUNT; ++i) {
            unsigned long sp = swbwa_cross_command.stack_pointer[i];
            if (sp < low) low = sp;
            if (sp > high) high = sp;
        }
        fprintf(stderr, "[cross-stack] task=%lu sp_min=0x%lx sp_max=0x%lx\n",
                swbwa_cross_command.sequence, low, high);
    }
}

typedef struct {
    void *segments;
    int initialized;
} swbwa_cross_runtime_t;

#if SWBWA_USE_CROSS_SEGMENT
static swbwa_cross_runtime_t swbwa_shared_cross_runtime;
#endif

static void swbwa_cross_runtime_init(swbwa_cross_runtime_t *runtime,
                                     swbwa_cpe_task_t *params)
{
    unsigned long host_gp;
    cpe_relocation_t relocation;
    double start_time;

    if (runtime->initialized) return;

    start_time = GetTime();
    swbwa_enable_cross_execution();
    runtime->segments = swbwa_allocate_cross_segments();
    swbwa_cross_base = runtime->segments;
    swbwa_cross_bytes = swbwa_cpe_data_start + swbwa_cpe_data_size -
                        swbwa_cpe_text_start;
    if (bwa_verbose >= 4)
        fprintf(stderr, "[DBG] cross segments base = 0x%lx\n",
                (unsigned long)runtime->segments);

    params->private_segment_copies = swbwa_allocate_private_segment_copies();
    params->completion_flags = swbwa_cpe_completion_flags;
    params->error_info = swbwa_cpe_error_info;
    params->cross_command = &swbwa_cross_command;
    memset(&swbwa_cross_command, 0, sizeof(swbwa_cross_command));
    swbwa_cross_dispatch_entry = (long)slave_swbwa_cross_dispatch -
        (long)swbwa_cpe_text_start + (long)runtime->segments;

    asm volatile("mov $29, %0\n\t":"=r"(host_gp)::);
    params->relocated_gp = (void*)((unsigned long)runtime->segments + host_gp -
                                  swbwa_cpe_text_start);
    params->segment_offset = (unsigned long)runtime->segments - swbwa_cpe_text_start;

    load_cpe_relocation(&relocation);
    params->tls_relocations = relocation.tls_relocations;
    params->tls_relocation_count = relocation.tls_count;

    swbwa_cpe_run((void*)slave_pass_para, params);
    swbwa_copy_segments(runtime->segments);
    swbwa_relocate_got(host_gp, swbwa_cpe_text_start,
                       (unsigned long)runtime->segments,
                       relocation.got_content, relocation.got_count);
    cpe_relocation_destroy(&relocation);

    swbwa_cpe_run((void*)slave_copy_priv_segment, params);
    swbwa_cpe_run((void*)slave_change_priv_segment, params);

    runtime->initialized = 1;
    if (bwa_verbose >= 4)
        fprintf(stderr, "[M::%s] initialized cross-segment runtime in %.3f sec\n",
                __func__, GetTime() - start_time);
}

static long swbwa_cross_entry(const swbwa_cross_runtime_t *runtime,
                              const void *entry)
{
    return (long)entry - (long)swbwa_cpe_text_start + (long)runtime->segments;
}


#if SWBWA_HOST_MPE_THREADS > 1
typedef struct {
    bseq1_t *seqs;
    const int *lengths;
    char *buffer;
    size_t sums[SWBWA_HOST_MPE_THREADS], offsets[SWBWA_HOST_MPE_THREADS];
    int errors[SWBWA_HOST_MPE_THREADS];
    int reads;
    size_t slack;
} sam_layout_t;

static void measure_sam_layout(void *opaque, int worker, int workers)
{
    sam_layout_t *task = opaque;
    size_t begin = (size_t)task->reads * worker / workers;
    size_t end = (size_t)task->reads * (worker + 1) / workers;
    size_t sum = 0, i;
    for (i = begin; i < end; ++i) {
        int length = task->lengths[i];
        if (length < 0 || sum > SIZE_MAX - (size_t)length - task->slack) {
            task->errors[worker] = 1;
            return;
        }
        sum += (size_t)length + task->slack;
    }
    task->sums[worker] = sum;
}

static void assign_sam_layout(void *opaque, int worker, int workers)
{
    sam_layout_t *task = opaque;
    size_t begin = (size_t)task->reads * worker / workers;
    size_t end = (size_t)task->reads * (worker + 1) / workers;
    size_t pos = task->offsets[worker], i;
    for (i = begin; i < end; ++i) {
        task->seqs[i].sam = task->buffer + pos;
#if !SWBWA_HOST_PREP_CPE_TERMINATORS
        if (task->slack) task->seqs[i].sam[task->lengths[i]] = '\0';
#endif
        pos += (size_t)task->lengths[i] + task->slack;
    }
}
#endif

#if SWBWA_LDM_UNIFIED
static unsigned ldm_policy_flag(const char *name, unsigned fallback)
{
    const char *value = getenv(name);
    if (value == NULL) return fallback;
    if (!strcmp(value, "0")) return 0;
    if (!strcmp(value, "1")) return 1;
    fprintf(stderr, "[E::LDM] %s must be 0 or 1\n", name);
    exit(EXIT_FAILURE);
}

static void ldm_policy_values(const char *name, unsigned *values)
{
    const char *text = getenv(name);
    if (text == NULL) return;
    for (int i = 0; i < SWBWA_LDM_SITE_COUNT; ++i) {
        char *end;
        unsigned long value = strtoul(text, &end, 10);
        if (*text < '0' || *text > '9' || end == text ||
            value > SWBWA_CPE_LDM_BYTES ||
            (i + 1 < SWBWA_LDM_SITE_COUNT ? *end != ',' : *end != '\0')) {
            fprintf(stderr, "[E::LDM] %s requires %d byte limits in [0,%d]\n",
                    name, SWBWA_LDM_SITE_COUNT, SWBWA_CPE_LDM_BYTES);
            exit(EXIT_FAILURE);
        }
        values[i] = (unsigned)value;
        text = end + (i + 1 < SWBWA_LDM_SITE_COUNT);
    }
}

static void ldm_policy_init(swbwa_ldm_policy_t *policy)
{
    const char *hints = getenv("SWBWA_LDM_SCRATCH_HINTS");
    const char *bitmap = getenv("SWBWA_LDM_POOL_BITMAP");
    swbwa_ldm_policy_default(policy);
    policy->profile = ldm_policy_flag("SWBWA_LDM_PROFILE", policy->profile);
    policy->heap_cache = ldm_policy_flag("SWBWA_LDM_POOL_CACHE", policy->heap_cache);
    policy->fast_realloc = ldm_policy_flag("SWBWA_LDM_GROW_IN_PLACE", policy->fast_realloc);
    if (bitmap) {
        if (strcmp(bitmap, "0") && strcmp(bitmap, "1") && strcmp(bitmap, "2")) {
            fprintf(stderr, "[E::LDM] pool bitmap must be 0, 1 or 2\n");
            exit(EXIT_FAILURE);
        }
        policy->pool_bitmap = (unsigned)(bitmap[0] - '0');
    }
    if (hints) {
        char *end;
        unsigned long value = strtoul(hints, &end, 0);
        if (!*hints || *end || value > 255) {
            fprintf(stderr, "[E::LDM] scratch hints must be a mask in [0,255]\n");
            exit(EXIT_FAILURE);
        }
        policy->scratch_hints = (unsigned)value;
    }
    ldm_policy_values("SWBWA_LDM_CAPS", policy->cap);
    ldm_policy_values("SWBWA_LDM_RESERVES", policy->reserve);
    /* Objects outside the audited owner-local sites may escape to the MPE. */
    if (policy->cap[SWBWA_LDM_SITE_OTHER]) {
        fprintf(stderr, "[E::LDM] unaudited allocations cannot enter private LDM\n");
        exit(EXIT_FAILURE);
    }
    if (bwa_verbose < 3) return;
    fprintf(stderr, "[CPE LDM policy] payload=%d profile=%u inplace=%u hints=%u heap_cache=%u bitmap=%u caps=",
            SWBWA_CPE_LDM_BYTES, policy->profile, policy->fast_realloc,
            policy->scratch_hints, policy->heap_cache, policy->pool_bitmap);
    for (int i = 0; i < SWBWA_LDM_SITE_COUNT; ++i)
        fprintf(stderr, "%s%u", i ? "," : "", policy->cap[i]);
    fprintf(stderr, " reserves=");
    for (int i = 0; i < SWBWA_LDM_SITE_COUNT; ++i)
        fprintf(stderr, "%s%u", i ? "," : "", policy->reserve[i]);
    fprintf(stderr, "\n");
}
#endif

/* With gzip enabled, callers hold the runtime lock. The address is permanent:
 * pass_para stores it in CPE TLS before the private segment is copied. */
static swbwa_cpe_task_t *swbwa_shared_params_locked(void)
{
    if (swbwa_shared_params == NULL) {
        swbwa_shared_params = checked_malloc_array(
            1, sizeof(*swbwa_shared_params), "CPE worker parameters");
        memset(swbwa_shared_params, 0, sizeof(*swbwa_shared_params));
#if SWBWA_LDM_UNIFIED
        ldm_policy_init(&swbwa_shared_params->ldm_policy);
#endif
    }
    return swbwa_shared_params;
}

#if SWBWA_ENABLE_CODEC
static pthread_once_t swbwa_codec_dispatch_once = PTHREAD_ONCE_INIT;
static int swbwa_codec_reader_dispatch;
static int swbwa_codec_mpe_fallback;
static pthread_mutex_t swbwa_codec_stats_mutex = PTHREAD_MUTEX_INITIALIZER;
#if SWBWA_ENABLE_GZIP_INPUT
extern int swbwa_codec_mpe_decode(swbwa_codec_batch *batch);
extern void swbwa_codec_execute_mpe(swbwa_codec_job *job);

/* One straggler here holds up every rank at the repair reduction. These
 * jobs already know their bit offsets and need no shared dictionary. */
static int swbwa_codec_inline_repair(swbwa_codec_batch *batch)
{
    if (!batch->count || batch->count > 4) return 0;
    for (unsigned i = 0; i < batch->count; ++i)
        if (batch->jobs[i].operation != SWBWA_CODEC_DISCOVER ||
            batch->jobs[i].known_start != 2) return 0;
    for (unsigned i = 0; i < batch->count; ++i)
        swbwa_codec_execute_mpe(&batch->jobs[i]);
    return 1;
}
#endif
static struct {
    uint64_t calls, direct_calls, mpe_calls, inline_repair_jobs;
    double handoff_s, lock_s, run_s, mpe_s, max_wait_s;
} swbwa_codec_dispatch_stats[2];

static void swbwa_codec_dispatch_configure(void)
{
    const char *setting = getenv("SWBWA_GZIP_CPE_DISPATCH");
    const char *value = setting ? setting : (SWBWA_ENABLE_GZIP_INPUT ? "hybrid" : "processor");
    if (strcmp(value, "processor") && strcmp(value, "reader") && strcmp(value, "hybrid"))
        err_fatal(__func__, "SWBWA_GZIP_CPE_DISPATCH must be processor, reader or hybrid");
#if SWBWA_ENABLE_GZIP_INPUT
    swbwa_codec_mpe_fallback = !strcmp(value, "hybrid");
#else
    if (!strcmp(value, "hybrid"))
        err_fatal(__func__, "hybrid codec dispatch requires gzip input");
#endif
#if SWBWA_USE_CROSS_SEGMENT
    swbwa_codec_reader_dispatch = strcmp(value, "processor") != 0;
#endif
    if (bwa_verbose >= 4 || (setting && strcmp(setting, "processor")))
        fprintf(stderr, "[CPE codec dispatch rank=%d] requested=%s effective=%s mpe_fallback=%d\n",
                swbwa_mpi_rank(), value,
                swbwa_codec_reader_dispatch ? "reader" : "processor", swbwa_codec_mpe_fallback);
}

typedef struct {
    swbwa_codec_batch *batch;
    double requested_at;
    double run_s, wait_s;
    int decode, direct, inline_repair;
} swbwa_codec_request_t;

static void swbwa_codec_record(const swbwa_codec_request_t *request,
                               double handoff, double lock_wait, int mpe)
{
    int index = request->decode;
    if (pthread_mutex_lock(&swbwa_codec_stats_mutex) != 0)
        err_fatal(__func__, "failed to lock codec counters");
    ++swbwa_codec_dispatch_stats[index].calls;
    swbwa_codec_dispatch_stats[index].direct_calls += request->direct;
    swbwa_codec_dispatch_stats[index].mpe_calls += mpe;
    if (request->inline_repair)
        swbwa_codec_dispatch_stats[index].inline_repair_jobs += request->batch->count;
    swbwa_codec_dispatch_stats[index].handoff_s += handoff;
    swbwa_codec_dispatch_stats[index].lock_s += lock_wait;
    if (mpe) swbwa_codec_dispatch_stats[index].mpe_s += request->run_s;
    else swbwa_codec_dispatch_stats[index].run_s += request->run_s;
    if (request->wait_s > swbwa_codec_dispatch_stats[index].max_wait_s)
        swbwa_codec_dispatch_stats[index].max_wait_s = request->wait_s;
    if (pthread_mutex_unlock(&swbwa_codec_stats_mutex) != 0)
        err_fatal(__func__, "failed to unlock codec counters");
}

#if SWBWA_USE_CROSS_SEGMENT
static pthread_once_t swbwa_codec_cross_once = PTHREAD_ONCE_INIT;

static void swbwa_codec_prepare_on_owner(void *unused)
{
    (void)unused;
    swbwa_cpe_runtime_lock();
    swbwa_cross_runtime_init(&swbwa_shared_cross_runtime, swbwa_shared_params_locked());
    swbwa_cpe_runtime_unlock();
}

static void swbwa_codec_prepare_cross(void)
{
    swbwa_pipeline_call_on_processor(swbwa_codec_prepare_on_owner, NULL);
}
#endif

/* Consume the caller's reservation; never release and re-acquire it between
 * a successful Reader probe and dispatch to the resident CPE team. */
static void swbwa_codec_run_locked(swbwa_codec_request_t *request, double entered_at)
{
    swbwa_codec_batch *batch = request->batch;
    double run_start = GetTime();
    request->wait_s = run_start - request->requested_at;
    if (batch->count != 0) {
        swbwa_cpe_task_t *params = swbwa_shared_params_locked();
#if SWBWA_USE_CROSS_SEGMENT
        swbwa_cross_runtime_init(&swbwa_shared_cross_runtime, params);
#endif
        params->codec_batch = batch;
#if SWBWA_USE_CROSS_SEGMENT
        swbwa_cross_run(swbwa_cross_entry(
            &swbwa_shared_cross_runtime, (void*)slave_swbwa_codec_cross));
#else
        swbwa_cpe_run_with_mpi_progress((void*)slave_swbwa_codec, params,
                                       SWBWA_CPE_PROGRESS_CODEC);
#endif
        params->codec_batch = NULL;
    }
    request->run_s = GetTime() - run_start;
    swbwa_cpe_runtime_unlock();
    swbwa_codec_record(request, entered_at - request->requested_at,
                       run_start - entered_at, 0);
}

static void swbwa_codec_run_exclusive(void *opaque)
{
    double entered_at = GetTime();
    swbwa_cpe_runtime_lock();
    swbwa_codec_run_locked(opaque, entered_at);
}

void swbwa_codec_runtime_launch(void *opaque_batch, double *run_s, double *wait_s)
{
    swbwa_codec_batch *batch = opaque_batch;
    swbwa_codec_request_t request;

    if (run_s != NULL) *run_s = 0;
    if (wait_s != NULL) *wait_s = 0;
    if (batch == NULL || batch->workers == 0 ||
        batch->workers > SWBWA_CPE_COUNT ||
        (batch->count != 0 && batch->jobs == NULL))
        err_fatal(__func__, "invalid CPE codec batch");
    request.batch = batch;
    request.requested_at = GetTime();
    request.run_s = request.wait_s = 0;
    request.decode = batch->count &&
        (batch->jobs[0].operation == SWBWA_CODEC_DISCOVER ||
         batch->jobs[0].operation == SWBWA_CODEC_RESOLVE);
    request.direct = request.inline_repair = 0;
    if (pthread_once(&swbwa_codec_dispatch_once, swbwa_codec_dispatch_configure) != 0)
        err_fatal(__func__, "failed to configure CPE codec dispatch");
#if SWBWA_USE_CROSS_SEGMENT
    if (request.decode && swbwa_codec_reader_dispatch) {
        /* The processor must initialize athread before Reader takes the lock. */
        if (pthread_once(&swbwa_codec_cross_once, swbwa_codec_prepare_cross) != 0)
            err_fatal(__func__, "failed to initialize CPE codec dispatcher");
    }
#endif
#if SWBWA_ENABLE_GZIP_INPUT
    if (request.decode && swbwa_codec_mpe_fallback) {
        double start = GetTime();
        request.inline_repair = swbwa_codec_inline_repair(batch);
        int done = request.inline_repair;
        if (!done) {
            start = GetTime();
            int error = pthread_mutex_trylock(&swbwa_cpe_runtime_mutex);
            if (error == 0) {
                if (swbwa_codec_reader_dispatch) {
                    request.direct = 1;
                    swbwa_codec_run_locked(&request, start);
                    goto report;
                }
                swbwa_cpe_runtime_unlock();
            } else if (error == EBUSY) {
                /* Bulk work can borrow free MPE helpers, but must not queue
                 * behind another user of the helper pool. */
                start = GetTime();
                done = swbwa_codec_mpe_decode(batch);
            } else {
                err_fatal(__func__, "failed to probe CPE runtime: %s", strerror(error));
            }
        }
        if (done) {
            request.run_s = GetTime() - start;
            request.wait_s = start - request.requested_at;
            swbwa_codec_record(&request, request.wait_s, 0, 1);
            goto report;
        }
    }
#endif
#if SWBWA_USE_CROSS_SEGMENT
    if (request.decode && swbwa_codec_reader_dispatch) {
        request.direct = 1;
        swbwa_codec_run_exclusive(&request);
    } else
#endif
        swbwa_pipeline_call_on_processor(swbwa_codec_run_exclusive, &request);
#if SWBWA_ENABLE_GZIP_INPUT
report:
#endif
    if (run_s != NULL) *run_s = request.run_s;
    if (wait_s != NULL) *wait_s = request.wait_s;
}

void swbwa_codec_runtime_report(FILE *stream)
{
    int i;
    if (pthread_mutex_lock(&swbwa_codec_stats_mutex) != 0)
        err_fatal(__func__, "failed to lock codec counters");
    for (i = 0; i < 2; ++i)
        fprintf(stream, "[CPE codec dispatch rank=%d] phase=%s calls=%" PRIu64
                " direct_calls=%" PRIu64 " handoff_s=%.6f lock_s=%.6f run_s=%.6f max_wait_s=%.6f"
                " mpe_calls=%" PRIu64 " mpe_s=%.6f inline_repair_jobs=%" PRIu64 "\n",
                swbwa_mpi_rank(), i ? "decode" : "encode",
                swbwa_codec_dispatch_stats[i].calls, swbwa_codec_dispatch_stats[i].direct_calls,
                swbwa_codec_dispatch_stats[i].handoff_s, swbwa_codec_dispatch_stats[i].lock_s,
                swbwa_codec_dispatch_stats[i].run_s, swbwa_codec_dispatch_stats[i].max_wait_s,
                swbwa_codec_dispatch_stats[i].mpe_calls, swbwa_codec_dispatch_stats[i].mpe_s,
                swbwa_codec_dispatch_stats[i].inline_repair_jobs);
    if (pthread_mutex_unlock(&swbwa_codec_stats_mutex) != 0)
        err_fatal(__func__, "failed to unlock codec counters");
}
#endif

/* Count R1 once in the same slices that the formatter will consume. */
int64_t swbwa_index_plain_block(char *r1, long long size, swbwa_fastq_partition_t *parts)
{
    int64_t records = 0;
#if SWBWA_ENABLE_CODEC
    swbwa_cpe_runtime_lock();
#endif
    swbwa_cpe_task_t *p = swbwa_shared_params_locked();
    p->fastq_buffer[0] = r1;
    p->fastq_size[0] = size;
    p->fastq_size[1] = 0;
    p->fastq_partitions = NULL;
    p->index_out = parts;
#if SWBWA_USE_CROSS_SEGMENT
    swbwa_cross_runtime_init(&swbwa_shared_cross_runtime, p);
    swbwa_cross_run(swbwa_cross_entry(&swbwa_shared_cross_runtime,
                                      (void*)slave_cpe_format_pre_cross));
#else
    swbwa_cpe_run_with_mpi_progress((void*)slave_cpe_format_pre, p, SWBWA_CPE_PROGRESS_FORMAT);
#endif
    p->index_out = NULL;
#if SWBWA_ENABLE_CODEC
    swbwa_cpe_runtime_unlock();
#endif
    for (int i = 0; i < SWBWA_CPE_COUNT; ++i) {
        parts[i].first_record = records;
        records += parts[i].records;
    }
    return records;
}

/* Format a physical input once, before the exact PE batch is known. The
 * caller holds onto the fields, not the raw FASTQ, until its last consumer. */
void swbwa_format_pe_block(swbwa_pe_block_t *block, char *r1, char *r2, long long size)
{
    worker_t w = {0};
    size_t capacity = size + 64 * SWBWA_CPE_COUNT;
    w.seqs = block->reads = checked_malloc_array(SWBWA_MAX_READS_PER_BATCH,
                                                  sizeof(*w.seqs), "PE descriptors");
    for (int m = 0; m < 2; ++m)
        block->storage[m] = checked_malloc_array(capacity, 1, "PE formatted fields");
#if SWBWA_ENABLE_CODEC
    swbwa_cpe_runtime_lock();
#endif
    swbwa_cpe_task_t *p = swbwa_shared_params_locked();
    p->worker_data = &w;
    p->fastq_buffer[0] = r1;
    p->fastq_buffer[1] = r2;
    p->fastq_size[0] = p->fastq_size[1] = size;
    p->fastq_partitions = NULL;
    p->formatted_buffer_size = capacity;
    p->formatted_buffer[0] = block->storage[0];
    p->formatted_buffer[1] = block->storage[1];
    p->pe_base_counts = block->bases;
#if SWBWA_USE_CROSS_SEGMENT
    swbwa_cross_runtime_init(&swbwa_shared_cross_runtime, p);
    swbwa_cross_run(swbwa_cross_entry(&swbwa_shared_cross_runtime,
                                      (void*)slave_cpe_format_pre_cross));
#else
    swbwa_cpe_run_with_mpi_progress((void*)slave_cpe_format_pre, p, SWBWA_CPE_PROGRESS_FORMAT);
#endif
    for (int i = 0; i < SWBWA_CPE_COUNT; ++i) {
        block->counts[i] = p->formatted_read_counts[i];
        block->pairs += block->counts[i];
    }
    p->worker_data = NULL;
    p->pe_base_counts = NULL;
#if SWBWA_ENABLE_CODEC
    swbwa_cpe_runtime_unlock();
#endif
}

void mem_process_seqs_merge2(const mem_opt_t *opt, const bwt_t *bwt, const bntseq_t *bns, const uint8_t *pac, int64_t n_processed, int *n2, bseq1_t **seqs2,
                             char* block_buffer, char* block_buffer2, long long block_size, long long block_size2, const mem_pestat_t *pes0,
                             int **sam_lengths_out, const swbwa_fastq_partition_t *partitions, swbwa_sam_ring_t *ring,
                             const swbwa_pe_block_t *formatted)
{
    int n = SWBWA_MAX_READS_PER_BATCH;
    worker_t w;
    swbwa_cpe_task_t *para;
    double ctime, rtime;
#if SWBWA_ENABLE_CODEC
    double wait_start = swbwa_cpe_progress_now();
    swbwa_cpe_runtime_lock();
    double wait_end = swbwa_cpe_progress_now();
    if (wait_start > 0.0 && wait_end >= wait_start)
        swbwa_alignment_runtime_wait_s += wait_end - wait_start;
#endif
    para = swbwa_shared_params_locked();
    ctime = cputime(); rtime = realtime();
    worker_init(&w, opt, bwt, bns, pac, n_processed, n, NULL, NULL);
    w.packed_sam = ring != NULL;
    w.seqs = checked_malloc_array(n, sizeof(*w.seqs), "formatted reads");

    long nn = (opt->flag&MEM_F_PE)? n>>1 : n;
    double t0 = GetTime();
    double tt0;


    tt0 = GetTime();

    static unsigned long batch_number;
    static char* tmp_block_buffer;
    static char* tmp_block_buffer2;
    static char* sam_blocks_static[SWBWA_PIPELINE_BUFFER_COUNT];
#if SWBWA_USE_CROSS_SEGMENT
    long format_entry;
    long pre_entry;
    long write_entry;
#endif

    batch_number++;
    if (!sam_blocks_static[0]) {
#if SWBWA_HOST_PREP_REUSE || SWBWA_HOST_PREP_CPE_TERMINATORS
        fprintf(stderr, "[host-prep] reuse=%d cpe_terminators=%d\n",
                SWBWA_HOST_PREP_REUSE, SWBWA_HOST_PREP_CPE_TERMINATORS);
#endif
        for(int i = 0; i < SWBWA_PIPELINE_BUFFER_COUNT; i++) {
            sam_blocks_static[i] = checked_malloc_array(SWBWA_CPE_FORMAT_BUFFER_BYTES, sizeof(*sam_blocks_static[i]), "static SAM block");
        }
    }

    if (!formatted && !tmp_block_buffer) {
        tmp_block_buffer = checked_malloc_array(SWBWA_CPE_FORMAT_BUFFER_BYTES, 1, "temporary FASTQ block");
        tmp_block_buffer2 = checked_malloc_array(SWBWA_CPE_FORMAT_BUFFER_BYTES, 1, "temporary paired FASTQ block");
    }
    para->work_item_count = nn;
    para->worker_data = (void*)&w;
#if SWBWA_HOST_PREP_REUSE
    /* Scratch is consumed only by this synchronous worker, never stage 3. */
    if (para->sam_records == NULL)
        para->sam_records = checked_malloc_array(n, sizeof(*para->sam_records), "CPE SAM pointers");
    if (para->sam_lengths == NULL)
        para->sam_lengths = checked_malloc_array(n, sizeof(*para->sam_lengths), "CPE SAM lengths");
#else
    para->sam_records = checked_malloc_array(n, sizeof(*para->sam_records), "CPE SAM pointers");
    para->sam_lengths = checked_malloc_array(n, sizeof(*para->sam_lengths), "CPE SAM lengths");
#endif
    para->pes = pes0;
    para->profile_counters = swbwa_cpe_profile_counters();
    para->matesw_profile = swbwa_cpe_matesw_profile();
    para->fastq_buffer[0] = block_buffer;
    para->fastq_buffer[1] = block_buffer2;
    para->fastq_size[0] = block_size;
    para->fastq_size[1] = block_size2;
    para->fastq_partitions = partitions;
    if (formatted) {
        para->pe_input = formatted;
        para->pe_destination = w.seqs;
        para->work_item_count = 0;
        for (const swbwa_pe_block_t *b = formatted; b; b = b->next)
            para->work_item_count += b->end - b->begin;
        if (para->work_item_count <= 0 || para->work_item_count > nn)
            err_fatal(__func__, "invalid logical PE batch size");
    }
    para->formatted_buffer[0] = tmp_block_buffer;
    para->formatted_buffer[1] = tmp_block_buffer2;
    para->formatted_buffer_size = SWBWA_CPE_FORMAT_BUFFER_BYTES;
#if !SWBWA_HOST_PREP_REUSE
    for(int i = 0; i < n; i++) para->sam_lengths[i] = 0;
#endif

#if SWBWA_USE_CROSS_SEGMENT
    /* Sample shared buffer placement; NULL R2 is normal for SE input. */
    if (bwa_verbose >= 4) {
        const void *tracked[5];
        int outside = 0;

        tracked[0] = block_buffer;
        tracked[1] = block_buffer2;
        tracked[2] = w.seqs;
        tracked[3] = para->sam_records;
        tracked[4] = para->sam_lengths;
        for (int i = 0; i < 5; i++)
            if (tracked[i] != NULL &&
                ((unsigned long)tracked[i] >> 40) != 0x58) ++outside;
        fprintf(stderr,
                "[xheap] batch=%lu fastq=%p,%p seqs=%p sam_rec=%p sam_len=%p outside_cross=%d\n",
                batch_number, tracked[0], tracked[1], tracked[2], tracked[3],
                tracked[4], outside);
    }
#endif


#if SWBWA_USE_CROSS_SEGMENT
    swbwa_cross_runtime_init(&swbwa_shared_cross_runtime, para);
    format_entry = swbwa_cross_entry(&swbwa_shared_cross_runtime, (void*)slave_cpe_format_pre_cross);
    pre_entry = swbwa_cross_entry(&swbwa_shared_cross_runtime, (void*)slave_worker12_s_pre_fast_cross);
    write_entry = swbwa_cross_entry(&swbwa_shared_cross_runtime, (void*)slave_worker12_s_fast_cross);
#endif
    t_work1_1 += GetTime() - tt0;


    tt0 = GetTime();
#if SWBWA_USE_CROSS_SEGMENT
    swbwa_cross_run(format_entry);
#else
    swbwa_cpe_run_with_mpi_progress(
        (void*)slave_cpe_format_pre, para, SWBWA_CPE_PROGRESS_FORMAT);
#endif

    if (bwa_verbose >= 4) fprintf(stderr, "[M::%s] CPE FASTQ formatting done\n", __func__);
    para->work_item_count = 0;
    for(int i = 0; i < SWBWA_CPE_COUNT; i++) {
        para->work_item_count += para->formatted_read_counts[i];
    }
    para->pe_input = NULL;
    para->pe_destination = NULL;
    free(block_buffer);
    free(block_buffer2);
#if SWBWA_HOST_PREP_REUSE
    /* Formatting does not read these arrays; clear only the active prefix. */
    if (para->work_item_count < 0 || para->work_item_count > nn)
        err_fatal(__func__, "formatted read count exceeds the per-batch capacity");
    n = (opt->flag&MEM_F_PE) ? para->work_item_count << 1 : para->work_item_count;
    memset(para->sam_lengths, 0, (size_t)n * sizeof(*para->sam_lengths));
#endif
    t_work1_2 += GetTime() - tt0;

    tt0 = GetTime();
    /* A fixed -I and SE retain the original fused path. Otherwise all pairs
     * in the logical batch contribute to one common insert distribution. */
    mem_pestat_t inferred[4];
    int infer = (opt->flag & MEM_F_PE) && !pes0;
    para->insert_samples = infer ? checked_malloc_array(para->work_item_count,
        sizeof(*para->insert_samples), "PE insert observations") : NULL;
    double pass_start = infer ? GetTime() : 0;
    for (int pass = 0; pass <= infer; ++pass) {
        if (pass) {
            double start = GetTime();
            t_pe_candidates += start - pass_start;
            swbwa_pestat_samples(opt, para->work_item_count, para->insert_samples, inferred);
            para->pes = inferred;
            pass_start = GetTime();
            t_pe_infer += pass_start - start;
        }
#if SWBWA_USE_CROSS_SEGMENT
        swbwa_cross_run(pre_entry);
#else
        swbwa_cpe_run_with_mpi_progress(
            (void*)slave_worker12_s_pre_fast, para, SWBWA_CPE_PROGRESS_ALIGN);
#endif
    }
    if (infer) t_pe_finish += GetTime() - pass_start;
    free(para->insert_samples);
    para->insert_samples = NULL;
    para->pes = pes0;
    if (bwa_verbose >= 4) fprintf(stderr, "slave pre done\n");
#if SWBWA_ENABLE_HOST_MALLOC_STATS
    swbwa_host_malloc_stats_cpe(para->heap_live, para->heap_peak,
                                NULL, SWBWA_CPE_COUNT);
#endif
    t_work1_3 += GetTime() - tt0;

    tt0 = GetTime();

    n = (opt->flag&MEM_F_PE) ? para->work_item_count << 1 : para->work_item_count;
    if (bwa_verbose >= 4) fprintf(stderr, "now n is %d\n", n);

    size_t now_f_block_pos = 0;
    const size_t slack = w.packed_sam ? 0 : SWBWA_SAM_RECORD_SLACK_BYTES;
    char* f_sam_block = sam_blocks_static[(batch_number - 1) % SWBWA_PIPELINE_BUFFER_COUNT];
#if SWBWA_HOST_MPE_THREADS > 1
    {
        sam_layout_t task = {0};
        task.seqs = w.seqs;
        task.lengths = para->sam_lengths;
        task.slack = slack;
        task.buffer = f_sam_block;
        task.reads = n;
        if (n < 0) err_fatal(__func__, "negative SAM record count");
        swbwa_host_workers_run_ready(measure_sam_layout, &task);
        for (int i = 0; i < SWBWA_HOST_MPE_THREADS; ++i) {
            if (task.errors[i] || task.sums[i] > SWBWA_CPE_FORMAT_BUFFER_BYTES - now_f_block_pos)
                err_fatal(__func__, "SAM output exceeds the per-batch buffer");
            task.offsets[i] = now_f_block_pos;
            now_f_block_pos += task.sums[i];
        }
        swbwa_host_workers_run_ready(assign_sam_layout, &task);
    }
#else
    for(int i = 0; i < n; i++) {
        if (para->sam_lengths[i] < 0)
            err_fatal(__func__, "negative SAM record length");
        if ((size_t)para->sam_lengths[i] + slack > SWBWA_CPE_FORMAT_BUFFER_BYTES - now_f_block_pos)
            err_fatal(__func__, "SAM output exceeds the per-batch buffer");
        w.seqs[i].sam = f_sam_block + now_f_block_pos;
#if !SWBWA_HOST_PREP_CPE_TERMINATORS
        if (slack) w.seqs[i].sam[para->sam_lengths[i]] = '\0';
#endif
        now_f_block_pos += (size_t)para->sam_lengths[i] + slack;
    }
#endif
    if (ring) {
        ring->data = f_sam_block;
        ring->bytes = now_f_block_pos;
        if (swbwa_output_publish_ring(ring) != 0)
            err_fatal(__func__, "failed to publish SAM extent: %s", strerror(errno));
    }
    /* The next batch may reuse para->sam_lengths while stage 3 is still writing. */
    if (sam_lengths_out != NULL) {
        *sam_lengths_out = NULL;
        if (n > 0) {
            *sam_lengths_out = checked_malloc_array(n, sizeof(**sam_lengths_out), "batch SAM lengths");
            memcpy(*sam_lengths_out, para->sam_lengths, (size_t)n * sizeof(**sam_lengths_out));
        }
    }
    t_work1_4 += GetTime() - tt0;


    tt0 = GetTime();
#if SWBWA_USE_CROSS_SEGMENT
    swbwa_cross_run(write_entry);
#else
    swbwa_cpe_run_with_mpi_progress(
        (void*)slave_worker12_s_fast, para, SWBWA_CPE_PROGRESS_SAM);
#endif
    t_work1_5 += GetTime() - tt0;
#if SWBWA_ENABLE_HOST_MALLOC_STATS
    swbwa_host_malloc_stats_cpe(para->heap_live, para->heap_peak,
                                para->pool_high_water, SWBWA_CPE_COUNT);
#endif

#if SWBWA_CPE_ALLOC_MODE == SWBWA_CPE_ALLOC_POOL
    if (bwa_verbose >= 4) {
        long peak = 0;
        int peak_cpe = 0;

        if (batch_number == 1)
            fprintf(stderr, "[CPE LDM config] mode=%d manual=%d auto=%d payload=%d budget=%d\n",
                    SWBWA_CPE_LDM_MODE,
                    SWBWA_CPE_MANUAL_LDM, SWBWA_CPE_LDM_ALLOC,
                    SWBWA_CPE_LDM_BYTES, SWBWA_LDM_SCRATCH_BUDGET_BYTES);

        for (int i = 0; i < SWBWA_CPE_COUNT; i++) {
            if (para->pool_high_water[i] > peak) {
                peak = para->pool_high_water[i];
                peak_cpe = i;
            }
        }
        long ldm_left = 0, ldm_peak = 0, ldm_refusals = 0;
        int ldm_cpe = 0;

        for (int i = 0; i < SWBWA_CPE_COUNT; i++) {
            if (para->ldm_outstanding[i] > ldm_left) {
                ldm_left = para->ldm_outstanding[i];
                ldm_cpe = i;
            }
            if (para->ldm_peak[i] > ldm_peak) ldm_peak = para->ldm_peak[i];
            ldm_refusals += para->ldm_refusals[i];
        }
        fprintf(stderr,
                "[CPE pool] batch=%lu peak=%ld bytes (%.1f%% of %lld) cpe=%d"
                " | LDM still_held=%ld (cpe=%d) peak=%ld refusals=%ld\n",
                batch_number, peak,
                100.0 * (double)peak / swbwa_host_pool_stride(),
                (long long)swbwa_host_pool_stride(), peak_cpe,
                ldm_left, ldm_cpe, ldm_peak, ldm_refusals);
#if SWBWA_CPE_LDM_ALLOC
        {
            static const char *names[] = {"other", "chain", "reference", "global_dp", "reg2aln",
                                          "query_dp", "extend_dp", "smem", "chain_seed", "context", "dedup_sort"};
            unsigned long peak_auto = 0, misses = 0, spills = 0, arenas = 0;
            unsigned long carried_max = 0, carried_sum = 0;
            unsigned long reserved = 0;
            for (int j = 0; j < SWBWA_LDM_SITE_COUNT; ++j) {
                swbwa_ldm_site_stats_t sum = {0};
                for (int i = 0; i < SWBWA_CPE_COUNT; ++i) {
                    const swbwa_ldm_site_stats_t *s = &para->ldm_alloc_stats[i].site[j];
                    sum.requests += s->requests; sum.bytes += s->bytes;
                    sum.small += s->small; sum.placed += s->placed;
#if SWBWA_LDM_UNIFIED
                    for (int k = 0; k < 6; ++k) {
                        sum.histogram[k] += s->histogram[k];
                        sum.placed_histogram[k] += s->placed_histogram[k];
                    }
                    if (s->peak_live > sum.peak_live) sum.peak_live = s->peak_live;
                    if (s->max_request > sum.max_request) sum.max_request = s->max_request;
                    sum.lifetime_events += s->lifetime_events;
                    sum.releases += s->releases;
#endif
                }
                fprintf(stderr, "[CPE LDM alloc] batch=%lu site=%s requests=%lu bytes=%lu small=%lu placed=%lu\n",
                        batch_number, names[j], sum.requests, sum.bytes, sum.small, sum.placed);
#if SWBWA_LDM_UNIFIED
                if (para->ldm_policy.profile) {
                    fprintf(stderr, "[LDM objects] batch=%lu site=%s peak_live=%lu max_request=%lu lifetime_events=%lu releases=%lu hist=",
                            batch_number, names[j], sum.peak_live, sum.max_request,
                            sum.lifetime_events, sum.releases);
                    for (int k = 0; k < 6; ++k)
                        fprintf(stderr, "%s%lu", k ? "," : "", sum.histogram[k]);
                    fprintf(stderr, " placed=");
                    for (int k = 0; k < 6; ++k)
                        fprintf(stderr, "%s%lu", k ? "," : "", sum.placed_histogram[k]);
                    fprintf(stderr, "\n");
                }
#endif
            }
            for (int i = 0; i < SWBWA_CPE_COUNT; ++i) {
                const swbwa_ldm_alloc_stats_t *s = &para->ldm_alloc_stats[i];
                if (s->peak > peak_auto) peak_auto = s->peak;
                misses += s->misses; spills += s->spills;
                arenas += s->arena_bytes != 0;
                carried_sum += s->carried_bytes;
                reserved += s->reserved;
                if (s->carried_bytes > carried_max) carried_max = s->carried_bytes;
            }
            fprintf(stderr, "[CPE LDM alloc] batch=%lu mode=%d capacity=%d peak=%lu misses=%lu spills=%lu arenas=%lu\n",
                    batch_number, SWBWA_CPE_LDM_ALLOC, SWBWA_CPE_LDM_BYTES,
                    peak_auto, misses, spills, arenas);
            fprintf(stderr, "[CPE LDM lifetime] batch=%lu carried_sum=%lu carried_max=%lu final_held=%ld\n",
                    batch_number, carried_sum, carried_max, ldm_left);
            fprintf(stderr, "[CPE LDM policy] batch=%lu reserve_rejections=%lu\n",
                    batch_number, reserved);
        }
#endif
    }
#endif

    *n2 = n;
    if (bwa_verbose >= 4) fprintf(stderr, "processed %d\n", *n2);

    *seqs2 = w.seqs;

    tt0 = GetTime();
#if !SWBWA_HOST_PREP_REUSE
    checked_free_array(para->sam_lengths);
    checked_free_array(para->sam_records);
#endif
    worker_destroy(&w);
    t_work1_6 += GetTime() - tt0;


    t_work1 += GetTime() - t0;

    if (bwa_verbose >= 3)
        fprintf(stderr, "[M::%s] Processed %d reads in %.3f CPU sec, %.3f real sec\n", __func__, n, cputime() - ctime, realtime() - rtime);
    para->worker_data = NULL;
#if SWBWA_ENABLE_CODEC
    swbwa_cpe_runtime_unlock();
#endif
}

void mem_process_seqs(const mem_opt_t *opt, const bwt_t *bwt, const bntseq_t *bns, const uint8_t *pac, int64_t n_processed, int n, bseq1_t *seqs, const mem_pestat_t *pes0)
{
	worker_t w;
	mem_pestat_t pes[4];
	double ctime, rtime;
	ctime = cputime(); rtime = realtime();
    worker_init(&w, opt, bwt, bns, pac, n_processed, n, seqs, &pes[0]);

    long nn = (opt->flag&MEM_F_PE)? n>>1 : n;
    double t0 = GetTime();
    double tt0;


    tt0 = GetTime();

    static swbwa_cpe_task_t *para;

    if (para == NULL) {
        para = checked_malloc_array(1, sizeof(*para), "CPE worker parameters");
    }
 
    para->work_item_count = nn;
    para->worker_data = (void*)&w;
    para->alignment_regions = checked_malloc_array(n, sizeof(*para->alignment_regions), "CPE alignment region vectors");

    for(int i = 0; i < n; i++) {
        para->alignment_regions[i].n = 0;
        para->alignment_regions[i].m = 0;
    }
    

    tt0 = GetTime();
    swbwa_cpe_run((void*)slave_worker1_s_pre_fast, para);
    if (bwa_verbose >= 4) fprintf(stderr, "slave pre done\n");
    t_work1_2 += GetTime() - tt0;
      
    tt0 = GetTime();
    for(int i = 0; i < n; i++) {
        w.regs[i].m = para->alignment_regions[i].n;
        w.regs[i].a = checked_malloc_array(w.regs[i].m, sizeof(*w.regs[i].a), "alignment regions for read");
        w.regs[i].n = 0;
    }
    t_work1_3 += GetTime() - tt0;

    tt0 = GetTime();
    swbwa_cpe_run((void*)slave_worker1_s_fast, para);
    if (bwa_verbose >= 4) fprintf(stderr, "slave round done\n");
    t_work1_4 += GetTime() - tt0;

    tt0 = GetTime();
    checked_free_array(para->alignment_regions);
    t_work1_5 += GetTime() - tt0;

    tt0 = GetTime();
	checked_free_array(w.aux);
    w.aux = NULL;
	if (opt->flag&MEM_F_PE) { // infer insert sizes if not provided
		if (pes0) memcpy(pes, pes0, 4 * sizeof(mem_pestat_t));
		else mem_pestat(opt, bns->l_pac, n, w.regs, pes);
	}
    t_work1_6 += GetTime() - tt0;
    t_work1 += GetTime() - t0;


    t0 = GetTime();

    para->sam_records = checked_malloc_array(n, sizeof(*para->sam_records), "CPE SAM pointers");
    para->sam_lengths = checked_malloc_array(n, sizeof(*para->sam_lengths), "CPE SAM lengths");
    for(int i = 0; i < n; i++) para->sam_lengths[i] = 0;

    double tt1 = GetTime();
    swbwa_cpe_run((void*)slave_worker2_s_pre_fast, para);


    t_work2_1 += GetTime() - tt1;

    tt1 = GetTime();
    for(int i = 0; i < n; i++) {
        w.seqs[i].sam = checked_malloc_array(para->sam_lengths[i] + 1, sizeof(*w.seqs[i].sam), "SAM record");
        w.seqs[i].is_new_addr = 1;
        memset(w.seqs[i].sam, 'A', para->sam_lengths[i] * sizeof(*w.seqs[i].sam));
        w.seqs[i].sam[(para->sam_lengths[i])] = '\0';
    }
    t_work2_2 += GetTime() - tt1;

    tt1 = GetTime();
    swbwa_cpe_run((void*)slave_worker2_s_fast, para);
    t_work2_3 += GetTime() - tt1;

    tt1 = GetTime();
    for(int i = 0; i < n; i++) {
        checked_free_array(w.regs[i].a);
    }
    checked_free_array(para->sam_lengths);
    checked_free_array(para->sam_records);
    t_work2_4 += GetTime() - tt1;

    tt1 = GetTime();
    worker_destroy(&w);
    t_work2_5 += GetTime() - tt1;

    t_work2 += GetTime() - t0;
	if (bwa_verbose >= 3)
		fprintf(stderr, "[M::%s] Processed %d reads in %.3f CPU sec, %.3f real sec\n", __func__, n, cputime() - ctime, realtime() - rtime);
}
