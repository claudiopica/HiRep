/******************************************************************************
 * spliteven.h -- split-even (frequency-splitting) estimator of disconnected
 * quark loops, ladder of [Giusti et al, arXiv:1903.10447, eqs. 5.8, 6.1].
 * See docs/spliteven/PLAN.md and USER_GUIDE.md.
 *
 * All loops are in HiRep's raw "4-spinor" convention (loop_tools.c
 * measure_bilinear_loops_4spinorfield): per time slice
 *     L_ig(t) = sum_x tr_spin[ Gt_ig^T  Dcal(x,x) ],   Gt includes c_ig = -i.
 * Per-t arrays are stored as hr_complex a[ig*GLB_T + t], ig=0..15, t global.
 ******************************************************************************/
#ifndef SPLITEVEN_H
#define SPLITEVEN_H

#include "spinor_field.h"
#include "suN_types.h"
#include "Observables/sources.h"

#ifdef __cplusplus
extern "C" {
#endif

#define SE_NGAMMA 16

/* out = D_m^{-1} in (one undiluted spinor field each). */
typedef void (*se_solve_f)(spinor_field *out, spinor_field *in, double m, void *ctx);
/* fill one noise vector; level = 1..M (1..M-1 gaps (m_l,m_{l+1}), M heavy), hit = 0..N-1, sub = 0..n_l-1 */
typedef void (*se_source_f)(spinor_field *eta, int level, int hit, int sub, void *ctx);

typedef struct se_ctx {
    int n_smr;           /* smearing operator S = G^(2 n_smr) */
    double alpha;
    suNf_field *HYP_f;   /* links of G (may be NULL iff n_smr == 0) */
    se_solve_f solve;
    void *solve_ctx;
    se_source_f source;
    void *source_ctx;
    void (*release)(void *); /* optional: free solver state (called before heavy option 6) */
    double precision;        /* heavy option 6 only */
    double HYP_weight[3];    /* heavy option 6 only */
    spinor_field *w;         /* workspace (se_ctx_init) */
    long nsolves;            /* counter, incremented by the kernels */
} se_ctx;

typedef struct se_ladder_par {
    int M;               /* number of masses (>= 2) */
    double *m;           /* m[0] < ... < m[M-1]; m[0] is the target mass */
    int N;               /* assembled hits */
    int *n_l;            /* n_l[0..M-1]: sub-hits of gap (m[k],m[k+1]) for k<M-1, heavy level for k=M-1 */
    int heavy_type;      /* 0 volume noise, 6 reference path */
    int print_levels;
} se_ladder_par;

/* Library setup */
void se_gammas_init(void);
const hr_complex *se_gamma_tilde(int ig); /* 4x4 row-major matrix Gt_ig (applied on the row index, incl. c_ig) */
void se_ctx_init(se_ctx *c);
void se_ctx_free(se_ctx *c);

/* Kernels. out has SE_NGAMMA*GLB_T entries (overwritten). */
void se_smear(se_ctx *c, spinor_field *f);
void se_contract_sink(spinor_field *left, spinor_field *right, hr_complex *out);   /* sum_x <left, Gt^T right>_x */
void se_gap_hit(se_ctx *c, spinor_field *eta, double mr, double ms, hr_complex *out); /* 2 solves, (ms-mr) applied */
void se_heavy_hit(se_ctx *c, spinor_field *eta, double m, hr_complex *out);           /* 1 solve */
/* heavy option 6: n hits through measure_loops_smeared(source_type 6); out[n][SE_NGAMMA*GLB_T] */
void se_heavy6(se_ctx *c, double m, int n, hr_complex *out);

/* Ladder. L[N][SE_NGAMMA*GLB_T] (overwritten); Llevel (optional) [M][N][...]: per-hit level means (level k -> index k-1). */
void se_ladder(se_ctx *c, const se_ladder_par *p, hr_complex *L, hr_complex *Llevel);
/* Reference-format output: "Number of noise vector" line is the caller's; this prints header + rows. */
void se_print_corr(const hr_complex *L, int N);

/* Production solver: calc_propagator (g5QMR) with true-residual assertion. */
typedef struct se_prod_solver se_prod_solver;
se_prod_solver *se_prod_solver_new(double acc);
void se_prod_solver_release(se_prod_solver *s);   /* free_propagator_eo if initialised */
void se_prod_solver_free(se_prod_solver *s);
void se_prod_solve(spinor_field *out, spinor_field *in, double m, void *ctx);
double se_prod_solver_maxres(const se_prod_solver *s);
long se_prod_solver_nsolves(const se_prod_solver *s);

extern void represent_smeared_field(suNg_field *HYP, suNf_field *HYP_f); /* loop_tools.c:35, declared in no header (P9) */

#ifdef __cplusplus
}
#endif
#endif
