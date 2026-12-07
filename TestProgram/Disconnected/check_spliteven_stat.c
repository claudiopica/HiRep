/*******************************************************************************
 * T7: stochastic unbiasedness on one quenched SU(2) configuration.
 * Exact L^std_{m1} (complete basis, CG, 4-spinor form) vs N=100 hits of the
 * split-even ladder (production solver) and of the reference estimator
 * (heavy option 6 at m1) as control.  z-scores, chi2, noise scaling.
 *
 * NOCOMPILE= BC_T_SF_ROTATED || BC_T_SF
 * NOCOMPILE= BC_T_THETA || BC_X_THETA || BC_Y_THETA || BC_Z_THETA
 * NOCOMPILE= WITH_GPU
 *******************************************************************************/
#include "se_test_common.h"

typedef struct {
    char cfg[256];
    int n_smr;
    double alpha, w0, w1, w2;
    input_record_t read[7];
} in_t;
static in_t IN = { .read = { { "cfg", "se:cfg = %s", STRING_T, IN.cfg },
                             { "n_smr", "se:n_smr = %d", INT_T, &IN.n_smr },
                             { "alpha", "se:alpha = %lf", DOUBLE_T, &IN.alpha },
                             { "w0", "HYP:weight0 = %lf", DOUBLE_T, &IN.w0 },
                             { "w1", "HYP:weight1 = %lf", DOUBLE_T, &IN.w1 },
                             { "w2", "HYP:weight2 = %lf", DOUBLE_T, &IN.w2 },
                             { NULL, NULL, INT_T, NULL } } };

static void src_z2(spinor_field *eta, int level, int hit, int sub, void *ctx) {
    (void)level; (void)hit; (void)sub; (void)ctx;
    z2_spinor_field(eta);
}

static const int CH[6] = { 0, 4, 8, 9, 10, 11 };

/* returns number of failing items; prints summary */
static int analyse(const char *name, const hr_complex *L, int N, const hr_complex *ex) {
    const int LEN = 16 * GLB_T;
    double zmax = 0, chi2 = 0;
    int nz = 0, nskip = 0;
    double *s1 = calloc(LEN * 2, sizeof(double)); /* single-hit std, Re and Im */
    for (int part = 0; part < 2; part++)
        for (int k = 0; k < LEN; k++) {
            double m = 0, v = 0;
            for (int i = 0; i < N; i++) { m += part ? cimag(L[(size_t)i * LEN + k]) : creal(L[(size_t)i * LEN + k]); }
            m /= N;
            for (int i = 0; i < N; i++) {
                double x = (part ? cimag(L[(size_t)i * LEN + k]) : creal(L[(size_t)i * LEN + k])) - m;
                v += x * x;
            }
            s1[part * LEN + k] = sqrt(v / (N - 1));
        }
    for (int a = 0; a < 6; a++)
        for (int t = 0; t < GLB_T; t++)
            for (int part = 0; part < 2; part++) {
                int k = CH[a] * GLB_T + t;
                double m = 0;
                for (int i = 0; i < N; i++) { m += part ? cimag(L[(size_t)i * LEN + k]) : creal(L[(size_t)i * LEN + k]); }
                m /= N;
                double e = part ? cimag(ex[k]) : creal(ex[k]);
                double sg = s1[part * LEN + k] / sqrt((double)N);
                if (sg < 1e-9) { nskip++; continue; } /* exactly-zero-variance parts (identically 0 by symmetry) */
                double z = (m - e) / sg;
                if (fabs(z) > zmax) { zmax = fabs(z); }
                chi2 += z * z;
                nz++;
            }
    /* noise scaling: block means of size n vs exact, normalised by single-hit std */
    double nn[3] = { 25, 50, 100 }, rms[3];
    for (int b = 0; b < 3; b++) {
        int n = (int)nn[b], nb = N / n;
        double acc = 0;
        long cnt = 0;
        for (int blk = 0; blk < nb; blk++)
            for (int a = 0; a < 6; a++)
                for (int t = 0; t < GLB_T; t++)
                    for (int part = 0; part < 2; part++) {
                        int k = CH[a] * GLB_T + t;
                        if (s1[part * LEN + k] < 1e-9) { continue; }
                        double m = 0;
                        for (int i = blk * n; i < (blk + 1) * n; i++) { m += part ? cimag(L[(size_t)i * LEN + k]) : creal(L[(size_t)i * LEN + k]); }
                        m /= n;
                        double e = part ? cimag(ex[k]) : creal(ex[k]);
                        double r = (m - e) / s1[part * LEN + k];
                        acc += r * r;
                        cnt++;
                    }
        rms[b] = sqrt(acc / cnt);
    }
    /* least-squares slope of log rms vs log n */
    double sx = 0, sy = 0, sxx = 0, sxy = 0;
    for (int b = 0; b < 3; b++) {
        double x = log(nn[b]), y = log(rms[b]);
        sx += x; sy += y; sxx += x * x; sxy += x * y;
    }
    double slope = (3 * sxy - sx * sy) / (3 * sxx - sx * sx);
    lprintf("RES", 0, "T7 %s: %d z-values (%d zero-variance parts skipped): max|z| = %.2f, chi2 = %.1f (dof ~ %d), rms err/sigma1 at n=25,50,100: %.3f %.3f %.3f (expected 0.158 0.112 0.079 x ~1)... fitted exponent = %.3f\n",
            name, nz, nskip, zmax, chi2, nz, rms[0], rms[1], rms[2], slope);
    free(s1);
    return (zmax > 4 || slope < -0.65 || slope > -0.35) ? 1 : 0;
}

int main(int argc, char *argv[]) {
    setup_process(&argc, &argv);
    setup_gauge_fields();
    IN.cfg[0] = 0; IN.n_smr = 1; IN.alpha = 0.3; IN.w0 = 0.75; IN.w1 = 0.6; IN.w2 = 0.3;
    read_input(IN.read, get_input_filename());
    double csw = 1.0;
#if defined(WITH_CLOVER) || defined(WITH_EXPCLOVER)
    set_csw(&csw);
#endif
    init_BCs(NULL);
    read_gauge_field(IN.cfg);
    represent_gauge_field();
    se_gammas_init();
    const int LEN = 16 * GLB_T;
    double m[3] = { 0.1, 0.3, 0.6 };
    suNg_field *HYP = alloc_suNg_field(&glattice);
    suNf_field *HYP_f = alloc_suNf_field(&glattice);
    double w[3] = { IN.w0, IN.w1, IN.w2 };
    HYP_smearing(HYP, u_gauge, w);
    represent_smeared_field(HYP, HYP_f);
    lprintf("MAIN", 0, "cfg %s plaq %f n_smr=%d alpha=%g\n", IN.cfg, avr_plaquette(), IN.n_smr, IN.alpha);

    /* exact L^std_{m1} */
    se_ctx cx;
    memset(&cx, 0, sizeof(cx));
    cx.n_smr = IN.n_smr; cx.alpha = IN.alpha; cx.HYP_f = HYP_f;
    se_ctx_init(&cx);
    hr_complex *ex = calloc(LEN, sizeof(hr_complex));
    spinor_field *src = alloc_spinor_field(4, &glattice), *pr = alloc_spinor_field(4, &glattice);
    long NV = 4L * NF * GLB_T * GLB_X * GLB_Y * GLB_Z;
    for (long g = 0; g < NV / 4; g++) {
        for (int b = 0; b < 4; b++) { se_test_unit_vector(&src[b], 4 * g + b); se_smear(&cx, &src[b]); }
        for (int b = 0; b < 4; b++) { se_cg_solve(&pr[b], &src[b], m[0], NULL); }
        se_test_contract_4sp(src, pr, ex);
    }
    global_sum((double *)ex, 2 * LEN);
    lprintf("MAIN", 0, "exact loops done; L_8 sum_t = %.6e\n", ({ double s = 0; for (int t = 0; t < GLB_T; t++) { s += creal(ex[8 * GLB_T + t]); } s; }));

    /* split-even ladder, production path */
    int N = 100;
    se_prod_solver *ps = se_prod_solver_new(1e-24);
    se_ctx c;
    memset(&c, 0, sizeof(c));
    c.n_smr = IN.n_smr; c.alpha = IN.alpha; c.HYP_f = HYP_f;
    c.solve = se_prod_solve; c.solve_ctx = ps; c.source = src_z2;
    c.release = (void (*)(void *))se_prod_solver_release;
    c.precision = 1e-24;
    c.HYP_weight[0] = IN.w0; c.HYP_weight[1] = IN.w1; c.HYP_weight[2] = IN.w2;
    se_ctx_init(&c);
    int nl[3] = { 1, 1, 1 };
    se_ladder_par p = { .M = 3, .m = m, .N = N, .n_l = nl, .heavy_type = 0, .print_levels = 0 };
    hr_complex *L = malloc(sizeof(hr_complex) * (size_t)N * LEN);
    se_ladder(&c, &p, L, NULL);
    int bad = analyse("split-even ladder (M=3)", L, N, ex);

    /* control: reference estimator (type 6) at m1 */
    se_heavy6(&c, m[0], N, L);
    bad += analyse("reference (type 6) control", L, N, ex);
    lprintf("MAIN", 0, "return_value= %d\n", bad);
    se_prod_solver_free(ps);
    finalize_process();
    return bad != 0;
}
