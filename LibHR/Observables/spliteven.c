/******************************************************************************
 * Split-even estimator of disconnected loops (frequency-splitting ladder).
 * Formulas: docs/spliteven/PLAN.md, SPLITEVEN_TASK.md section 3.
 *
 * NOCOMPILE= BC_T_SF_ROTATED || BC_T_SF
 * NOCOMPILE= BC_T_THETA || BC_X_THETA || BC_Y_THETA || BC_Z_THETA
 * NOCOMPILE= WITH_GPU
 ******************************************************************************/

#include "observables.h"
#include "libhr_core.h"
#include "io.h"
#include "utils.h"
#include "memory.h"
#include "update.h"
#include "inverters.h"
#include "Observables/spliteven.h"
#include <string.h>
#include <sys/time.h>

#if (!defined(BC_T_SF_ROTATED) && !defined(BC_T_SF) && !defined(FERMION_THETA) && !defined(WITH_GPU))

#define NG16 SE_NGAMMA

/* ---------------------------------------------------------------- gammas -- */
static hr_complex Gt[NG16][4][4]; /* matrix applied by the macro on the row index, times c_ig */
static int gammas_ready = 0;

static void apply_macro(int ig, suNf_spin_matrix *s, suNf_spin_matrix *r) {
    switch (ig) {
    case 0: _g5_spinmatrix(*s, *r); break;
    case 1: _g1_spinmatrix(*s, *r); break;
    case 2: _g2_spinmatrix(*s, *r); break;
    case 3: _g3_spinmatrix(*s, *r); break;
    case 4: _g5g0_spinmatrix(*s, *r); break;
    case 5: _g0g1_spinmatrix(*s, *r); break;
    case 6: _g0g2_spinmatrix(*s, *r); break;
    case 7: _g0g3_spinmatrix(*s, *r); break;
    case 8: *s = *r; break;
    case 9: _g5g1_spinmatrix(*s, *r); break;
    case 10: _g5g2_spinmatrix(*s, *r); break;
    case 11: _g5g3_spinmatrix(*s, *r); break;
    case 12: _g0_spinmatrix(*s, *r); break;
    case 13: _g5g0g1_spinmatrix(*s, *r); break;
    case 14: _g5g0g2_spinmatrix(*s, *r); break;
    case 15: _g5g0g3_spinmatrix(*s, *r); break;
    }
}

void se_gammas_init(void) {
    for (int ig = 0; ig < NG16; ig++) {
        /* c_ig = -i except for ig in {0,1,2,3,8,12} (loop_tools.c:172-182) */
        int minus_i = !(ig == 0 || ig == 1 || ig == 2 || ig == 3 || ig == 8 || ig == 12);
        for (int j = 0; j < 4; j++) {
            suNf_spin_matrix r, s;
            _spinmatrix_zero(r);
            _spinmatrix_zero(s);
            r.c[j].c[0].c[0] = 1.0;
            apply_macro(ig, &s, &r);
            for (int i = 0; i < 4; i++) {
                Gt[ig][i][j] = s.c[i].c[0].c[0] * (minus_i ? -I : 1.0);
            }
        }
    }
    gammas_ready = 1;
}

const hr_complex *se_gamma_tilde(int ig) {
    if (!gammas_ready) { se_gammas_init(); }
    return &Gt[ig][0][0];
}

/* ------------------------------------------------------------- context ---- */
#define SE_NW 5 /* workspace fields: 0 eta, 1 g5eta/left, 2 right, 3 smear tmp, 4 spare */

void se_ctx_init(se_ctx *c) {
    c->w = alloc_spinor_field(SE_NW, &glattice);
    c->nsolves = 0;
    if (!gammas_ready) { se_gammas_init(); }
}

void se_ctx_free(se_ctx *c) {
    free_spinor_field(c->w);
    c->w = NULL;
}

static double wall(void) {
    struct timeval tv;
    gettimeofday(&tv, 0);
    return tv.tv_sec + 1e-6 * tv.tv_usec;
}

/* S = G^(2 n_smr), G = one gaussian_smearing step (loop_tools.c:709-718). tmp = c->w[3] */
void se_smear(se_ctx *c, spinor_field *f) {
    if (c->n_smr <= 0) { return; }
    error(c->HYP_f == NULL, 1, "se_smear [spliteven.c]", "n_smr > 0 needs HYP_f");
    spinor_field *tmp = &c->w[3];
    for (int i = 0; i < c->n_smr; i++) {
        gaussian_smearing(tmp, f, c->HYP_f, c->alpha);
        gaussian_smearing(f, tmp, c->HYP_f, c->alpha);
    }
}

/* ----------------------------------------------------------- contraction -- */
/* out[ig*GLB_T+t] = sum_{x in slice t} sum_{al,al'} Gt[ig][al'][al] <left_al, right_al'>  (colour-summed) */
void se_contract_sink(spinor_field *left, spinor_field *right, hr_complex *out) {
    memset(out, 0, sizeof(hr_complex) * NG16 * GLB_T);
    for (int t = 0; t < T; t++) {
        int tg = (zerocoord[0] + t + GLB_T) % GLB_T;
        for (int x = 0; x < X; x++)
            for (int y = 0; y < Y; y++)
                for (int z = 0; z < Z; z++) {
                    int ix = ipt(t, x, y, z);
                    suNf_spinor *pl = _FIELD_AT(left, ix);
                    suNf_spinor *pr = _FIELD_AT(right, ix);
                    hr_complex m[4][4];
                    for (int a = 0; a < 4; a++)
                        for (int b = 0; b < 4; b++) {
                            hr_complex s = 0;
                            for (int col = 0; col < NF; col++) {
                                s += conj(pl->c[a].c[col]) * pr->c[b].c[col];
                            }
                            m[a][b] = s;
                        }
                    for (int ig = 0; ig < NG16; ig++) {
                        hr_complex s = 0;
                        for (int a = 0; a < 4; a++)
                            for (int b = 0; b < 4; b++) {
                                s += Gt[ig][b][a] * m[a][b];
                            }
                        out[ig * GLB_T + tg] += s;
                    }
                }
    }
    global_sum((double *)out, 2 * NG16 * GLB_T);
}

/* ----------------------------------------------------------------- kernels */
void se_gap_hit(se_ctx *c, spinor_field *eta, double mr, double ms, hr_complex *out) {
    spinor_field *g5eta = &c->w[1], *right = &c->w[2];
    spinor_field *left = &c->w[4];
    g5_spinor_field(g5eta, eta);
    c->solve(left, g5eta, mr, c->solve_ctx);     /* D_r^{-1} g5 eta */
    g5_assign_spinor_field(left);                /* g5 D_r^{-1} g5 eta */
    c->solve(right, eta, ms, c->solve_ctx);      /* D_s^{-1} eta */
    c->nsolves += 2;
    se_smear(c, left);
    se_smear(c, right);
    se_contract_sink(left, right, out);
    double dm = ms - mr;
    for (int i = 0; i < NG16 * GLB_T; i++) {
        out[i] *= dm;
    }
}

void se_heavy_hit(se_ctx *c, spinor_field *eta, double m, hr_complex *out) {
    spinor_field *s = &c->w[1], *p = &c->w[2];
    copy_spinor_field(s, eta);
    se_smear(c, s);                              /* S eta */
    c->solve(p, s, m, c->solve_ctx);             /* D^{-1} S eta */
    c->nsolves += 1;
    se_contract_sink(s, p, out);                 /* <S eta, Gt^T D^{-1} S eta> */
}

void se_heavy6(se_ctx *c, double m, int n, hr_complex *out) {
    if (c->release) { c->release(c->solve_ctx); }  /* P4: no initialised propagator across the call */
    int lvl = logger_getlevel("CORR");
    logger_setlevel("CORR", -1);
    data_storage_array *ret = NULL;
    double mm[1] = { m };
    double w[3] = { c->HYP_weight[0], c->HYP_weight[1], c->HYP_weight[2] };
    measure_loops_smeared(mm, n, 0, c->precision, 6, 0, c->n_smr, c->alpha, w, STORE, &ret);
    logger_setlevel("CORR", lvl);
    lprintf("SPLITEVEN", 0, "heavy option 6: %d hits done (4*%d solves each)\n", n, GLB_T); /* P10: flush logger tag cache */
    for (int k = 0; k < n; k++)
        for (int ig = 0; ig < NG16; ig++)
            for (int t = 0; t < GLB_T; t++) {
                int ir[4] = { k, ig, t, 0 }, ii[4] = { k, ig, t, 1 };
                out[k * NG16 * GLB_T + ig * GLB_T + t] = *data_storage_element(ret, 0, ir) + I * *data_storage_element(ret, 0, ii);
            }
    free_data_storage(ret);
    c->nsolves += 4L * GLB_T * n;
}

/* ----------------------------------------------------------------- ladder - */
void se_ladder(se_ctx *c, const se_ladder_par *p, hr_complex *L, hr_complex *Llevel) {
    const int M = p->M, N = p->N, LEN = NG16 * GLB_T;
    error(M < 2, 1, "se_ladder [spliteven.c]", "need at least 2 masses");
    hr_complex *loc = malloc(sizeof(hr_complex) * LEN);
    hr_complex *lev = malloc(sizeof(hr_complex) * (size_t)N * LEN);
    spinor_field *eta = &c->w[0];
    memset(L, 0, sizeof(hr_complex) * (size_t)N * LEN);

    if (p->print_levels) {
        lprintf("SPLITEVEN", 0, "LEVEL format: LEVEL level hit sub t ig Re Im (level l<M: gap (m_l,m_{l+1}) incl. (m_{l+1}-m_l); level M: heavy)\n");
    }
    for (int lv = 1; lv <= M; lv++) {
        int nl = p->n_l[lv - 1];
        int heavy = (lv == M);
        long s0 = c->nsolves;
        double t0 = wall();
        memset(lev, 0, sizeof(hr_complex) * (size_t)N * LEN);
        for (int i = 0; i < N; i++) {
            hr_complex *mean = lev + (size_t)i * LEN;
            hr_complex *sub6 = NULL;
            if (heavy && p->heavy_type == 6) {
                sub6 = malloc(sizeof(hr_complex) * (size_t)nl * LEN);
                se_heavy6(c, p->m[M - 1], nl, sub6);
            }
            for (int s = 0; s < nl; s++) {
                hr_complex *val = loc;
                if (sub6) {
                    val = sub6 + (size_t)s * LEN;
                } else {
                    c->source(eta, lv, i, s, c->source_ctx);
                    if (heavy) {
                        se_heavy_hit(c, eta, p->m[M - 1], loc);
                    } else {
                        se_gap_hit(c, eta, p->m[lv - 1], p->m[lv], loc);
                    }
                }
                for (int k = 0; k < LEN; k++) {
                    mean[k] += val[k] / nl;
                }
                if (p->print_levels) {
                    for (int t = 0; t < GLB_T; t++)
                        for (int ig = 0; ig < NG16; ig++) {
                            hr_complex v = val[ig * GLB_T + t];
                            lprintf("SPLITEVEN", 0, "LEVEL %d %d %d %d %d %3.10e %3.10e\n", lv, i, s, t, ig, creal(v), cimag(v));
                        }
                }
            }
            free(sub6);
            for (int k = 0; k < LEN; k++) {
                L[(size_t)i * LEN + k] += mean[k];
            }
        }
        if (Llevel) { memcpy(Llevel + (size_t)(lv - 1) * N * LEN, lev, sizeof(hr_complex) * (size_t)N * LEN); }
        lprintf("SPLITEVEN", 0, "COST level %d (%s) hits %d sub %d solves %ld time %.3f s\n", lv,
                heavy ? (p->heavy_type == 6 ? "heavy,type6" : "heavy,type0") : "gap", N, nl, c->nsolves - s0, wall() - t0);
    }
    free(loc);
    free(lev);
}

void se_print_corr(const hr_complex *L, int N) {
    const int LEN = NG16 * GLB_T;
    lprintf("SPLITEVEN", 0, "assembled loops follow in the CORR block\n"); /* P10: new tag before CORR */
    for (int i = 0; i < N; i++)
        for (int t = 0; t < GLB_T; t++)
            for (int ig = 0; ig < NG16; ig++) {
                if (i == 0 && t == 0 && ig == 0) { lprintf("CORR", 0, "Output format  [t iGamma iSource Re Im] \n"); }
                hr_complex v = L[(size_t)i * LEN + ig * GLB_T + t];
                lprintf("CORR", 0, "%i %i %i %3.10e %3.10e \n", t, ig, i, creal(v), cimag(v));
            }
}

/* ------------------------------------------------------ production solver - */
struct se_prod_solver {
    double acc;
    int init;
    double mass;
    long nsolves;
    double maxres;
    double tsolve;
    spinor_field *r;
};

se_prod_solver *se_prod_solver_new(double acc) {
    se_prod_solver *s = calloc(1, sizeof(*s));
    s->acc = acc;
    s->r = alloc_spinor_field(1, &glattice);
    return s;
}

void se_prod_solver_release(se_prod_solver *s) {
    if (s->init) {
        free_propagator_eo();
        s->init = 0;
    }
}

void se_prod_solver_free(se_prod_solver *s) {
    se_prod_solver_release(s);
    free_spinor_field(s->r);
    free(s);
}

double se_prod_solver_maxres(const se_prod_solver *s) {
    return s->maxres;
}
long se_prod_solver_nsolves(const se_prod_solver *s) {
    return s->nsolves;
}

void se_prod_solve(spinor_field *out, spinor_field *in, double m, void *ctx) {
    se_prod_solver *s = (se_prod_solver *)ctx;
    if (s->init && s->mass != m) { se_prod_solver_release(s); } /* P4 */
    if (!s->init) {
        double mm[1] = { m };
        init_propagator_eo(1, mm, s->acc);
        s->init = 1;
        s->mass = m;
    }
    double t0 = wall();
    zero_spinor_field(out); /* P5: non-zero output = initial guess */
    calc_propagator(out, in, 1);
    s->tsolve += wall() - t0;
    s->nsolves++;
#if defined(WITH_CLOVER) || defined(WITH_EXPCLOVER)
    Cphi(m, s->r, out);
#else
    Dphi(m, s->r, out);
#endif
    sub_assign_spinor_field(s->r, in);
    double res = sqrt(sqnorm_spinor_field(s->r) / sqnorm_spinor_field(in));
    if (res > s->maxres) { s->maxres = res; }
    /* g5QMR stops at squared relative residual <= 0.5*acc (D5); abort at 10*sqrt(acc) */
    if (res > 10. * sqrt(s->acc)) {
        lprintf("SPLITEVEN", 0, "ERROR solver residual %e exceeds 10*sqrt(acc)=%e at mass %g\n", res, 10. * sqrt(s->acc), m);
        error(1, 1, "se_prod_solve [spliteven.c]", "true residual of calc_propagator too large");
    }
}

#endif
