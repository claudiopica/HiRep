/*******************************************************************************
 * T8: variance and cost report (no pass/fail) on one quenched SU(2) cfg.
 * Per estimator: variance per hit of L(t) (averaged over t) and of (1/T) sum_t L(t),
 * both for the complex value ("tot": what complex-product analyses see) and for the
 * component that carries the signal ("sig": Re for ig 0,8; Im for ig 4,9,10,11).
 * Cost per hit: solves and wall time.
 *
 * NOCOMPILE= BC_T_SF_ROTATED || BC_T_SF
 * NOCOMPILE= BC_T_THETA || BC_X_THETA || BC_Y_THETA || BC_Z_THETA
 * NOCOMPILE= WITH_GPU
 *******************************************************************************/
#include "se_test_common.h"
#include <sys/time.h>

typedef struct {
    char cfg[256];
    int n_smr;
    double alpha, w0, w1, w2;
    double m1, m2, m3, prec, csw;
    int ns, nr, pilot;
    input_record_t read[15];
} in_t;
static in_t IN = { .read = { { "cfg", "se:cfg = %s", STRING_T, IN.cfg },
                             { "n_smr", "se:n_smr = %d", INT_T, &IN.n_smr },
                             { "alpha", "se:alpha = %lf", DOUBLE_T, &IN.alpha },
                             { "w0", "HYP:weight0 = %lf", DOUBLE_T, &IN.w0 },
                             { "w1", "HYP:weight1 = %lf", DOUBLE_T, &IN.w1 },
                             { "w2", "HYP:weight2 = %lf", DOUBLE_T, &IN.w2 },
                             { "m1", "se:m1 = %lf", DOUBLE_T, &IN.m1 },
                             { "m2", "se:m2 = %lf", DOUBLE_T, &IN.m2 },
                             { "m3", "se:m3 = %lf", DOUBLE_T, &IN.m3 },
                             { "prec", "se:precision = %lf", DOUBLE_T, &IN.prec },
                             { "csw", "se:csw = %lf", DOUBLE_T, &IN.csw },
                             { "ns", "se:ns = %d", INT_T, &IN.ns },
                             { "nr", "se:nr = %d", INT_T, &IN.nr },
                             { "pilot", "se:pilot = %d", INT_T, &IN.pilot },
                             { NULL, NULL, INT_T, NULL } } };

static const int CH[6] = { 0, 4, 8, 9, 10, 11 };

static double wall(void) {
    struct timeval tv;
    gettimeofday(&tv, 0);
    return tv.tv_sec + 1e-6 * tv.tv_usec;
}
static void src_z2(spinor_field *eta, int level, int hit, int sub, void *ctx) {
    (void)level; (void)hit; (void)sub; (void)ctx;
    z2_spinor_field(eta);
}

static void report(const char *name, const hr_complex *L, int N, long solves, double secs) {
    const int LEN = 16 * GLB_T;
    for (int a = 0; a < 6; a++) {
        int ig = CH[a];
        int im = !(ig == 0 || ig == 8);
        double v[4] = { 0, 0, 0, 0 }; /* t tot, t sig, avg tot, avg sig */
        for (int t = -1; t < GLB_T; t++) { /* t = -1: time average */
            hr_complex mean = 0;
            double s_re = 0, s_im = 0;
            hr_complex *x = malloc(sizeof(hr_complex) * N);
            for (int i = 0; i < N; i++) {
                if (t >= 0) {
                    x[i] = L[(size_t)i * LEN + ig * GLB_T + t];
                } else {
                    x[i] = 0;
                    for (int u = 0; u < GLB_T; u++) { x[i] += L[(size_t)i * LEN + ig * GLB_T + u] / GLB_T; }
                }
                mean += x[i] / N;
            }
            for (int i = 0; i < N; i++) {
                double dr = creal(x[i] - mean), di = cimag(x[i] - mean);
                s_re += dr * dr / (N - 1);
                s_im += di * di / (N - 1);
            }
            free(x);
            if (t >= 0) {
                v[0] += (s_re + s_im) / GLB_T;
                v[1] += (im ? s_im : s_re) / GLB_T;
            } else {
                v[2] = s_re + s_im;
                v[3] = im ? s_im : s_re;
            }
        }
        lprintf("RES", 0, "T8VAR %s %d %.6e %.6e %.6e %.6e\n", name, ig, v[0], v[1], v[2], v[3]);
    }
    for (int a = 0; a < 6; a++) {
        int ig = CH[a];
        int im = !(ig == 0 || ig == 8);
        double sum = 0, sum2 = 0;
        for (int i = 0; i < N; i++) {
            double x = 0;
            for (int u = 0; u < GLB_T; u++) {
                hr_complex v = L[(size_t)i * LEN + ig * GLB_T + u];
                x += (im ? cimag(v) : creal(v)) / GLB_T;
            }
            sum += x;
            sum2 += x * x;
        }
        double mean = sum / N;
        lprintf("RES", 0, "T8MEAN %s %d %.10e %.10e\n", name, ig, mean, sqrt((sum2 - N * mean * mean) / (N - 1) / N));
    }
    lprintf("RES", 0, "T8COST %s %d %.4f %.6e\n", name, N, (double)solves / N, secs / N);
}

int main(int argc, char *argv[]) {
    setup_process(&argc, &argv);
    setup_gauge_fields();
    IN.cfg[0] = 0; IN.n_smr = 1; IN.alpha = 0.3; IN.w0 = 0.75; IN.w1 = 0.6; IN.w2 = 0.3;
    IN.m1 = 0.1; IN.m2 = 0.3; IN.m3 = 0.6; IN.prec = 1e-24; IN.csw = 1.0; IN.ns = 400; IN.nr = 200; IN.pilot = 0;
    read_input(IN.read, get_input_filename());
    double csw = IN.csw;
#if defined(WITH_CLOVER) || defined(WITH_EXPCLOVER)
    set_csw(&csw);
#endif
    init_BCs(NULL);
    read_gauge_field(IN.cfg);
    represent_gauge_field();
    se_gammas_init();
    const int LEN = 16 * GLB_T;
    double m[3] = { IN.m1, IN.m2, IN.m3 };
    suNg_field *HYP = alloc_suNg_field(&glattice);
    suNf_field *HYP_f = alloc_suNf_field(&glattice);
    double w[3] = { IN.w0, IN.w1, IN.w2 };
    HYP_smearing(HYP, u_gauge, w);
    represent_smeared_field(HYP, HYP_f);

    se_prod_solver *ps = se_prod_solver_new(IN.prec);
    se_ctx c;
    memset(&c, 0, sizeof(c));
    c.n_smr = IN.n_smr; c.alpha = IN.alpha; c.HYP_f = HYP_f;
    c.solve = se_prod_solve; c.solve_ctx = ps; c.source = src_z2;
    c.release = (void (*)(void *))se_prod_solver_release;
    c.precision = IN.prec;
    c.HYP_weight[0] = IN.w0; c.HYP_weight[1] = IN.w1; c.HYP_weight[2] = IN.w2;
    se_ctx_init(&c);

    const int NR = IN.nr, NS = IN.ns;
    /* se:pilot = 1: only the three estimators of the difference m1 - m2 (cheap enough for production volumes) */
    hr_complex *L = malloc(sizeof(hr_complex) * (size_t)NS * LEN);
    spinor_field *eta = alloc_spinor_field(1, &glattice);
    long s0;
    double t0;
#define START s0 = c.nsolves; t0 = wall()
#define STOP(name, n) report(name, L, n, c.nsolves - s0, wall() - t0)

    if (!IN.pilot) {
    START; se_heavy6(&c, m[0], NR, L); STOP("ref_type6_m1", NR);
    START;
    for (int i = 0; i < NS; i++) { z2_spinor_field(eta); se_heavy_hit(&c, eta, m[0], L + (size_t)i * LEN); }
    STOP("std_volume_m1", NS);
    for (int k = 0; k < 2; k++) {
        START;
        for (int i = 0; i < NS; i++) { z2_spinor_field(eta); se_gap_hit(&c, eta, m[k], m[k + 1], L + (size_t)i * LEN); }
        STOP(k == 0 ? "gap_m1_m2" : "gap_m2_m3", NS);
    }
    START;
    for (int i = 0; i < NS; i++) { z2_spinor_field(eta); se_heavy_hit(&c, eta, m[2], L + (size_t)i * LEN); }
    STOP("heavy_type0_m3", NS);
    START; se_heavy6(&c, m[2], NR, L); STOP("heavy_type6_m3", NR);

    }
    /* Trace differences L(m_r) - L(m_s) with three estimators, each using the same noise at both masses:
     * split-even (gap kernel), standard volume noise, time+spin dilution (reference path). */
    {
        int *state = malloc(sizeof(int) * rlxd_size());
        hr_complex *Ls = malloc(sizeof(hr_complex) * (size_t)NS * LEN);
        const char *nm[2][3] = { { "diff_split_12", "diff_std_12", "diff_dil_12" }, { "diff_split_23", "diff_std_23", "diff_dil_23" } };

        /* control: the reference path must reproduce itself after an RNG reset */
        rlxd_get(state);
        se_heavy6(&c, m[0], 1, L);
        rlxd_reset(state);
        se_heavy6(&c, m[0], 1, Ls);
        double dmax = 0;
        for (int i = 0; i < LEN; i++) { dmax = fmax(dmax, cabs(L[i] - Ls[i])); }
        lprintf("RES", 0, "T8NOISE max abs difference after RNG reset %.3e\n", dmax);

        for (int k = 0; k < (IN.pilot ? 1 : 2); k++) {
            START;
            for (int i = 0; i < NS; i++) { z2_spinor_field(eta); se_gap_hit(&c, eta, m[k], m[k + 1], L + (size_t)i * LEN); }
            STOP(nm[k][0], NS);
            START;
            for (int i = 0; i < NS; i++) {
                z2_spinor_field(eta);
                se_heavy_hit(&c, eta, m[k], L + (size_t)i * LEN);
                se_heavy_hit(&c, eta, m[k + 1], Ls + (size_t)i * LEN);
                for (int q = 0; q < LEN; q++) { L[(size_t)i * LEN + q] -= Ls[(size_t)i * LEN + q]; }
            }
            STOP(nm[k][1], NS);
            START;
            rlxd_get(state);
            se_heavy6(&c, m[k], NR, L);
            rlxd_reset(state);
            se_heavy6(&c, m[k + 1], NR, Ls);
            for (size_t q = 0; q < (size_t)NR * LEN; q++) { L[q] -= Ls[q]; }
            STOP(nm[k][2], NR);
        }
        free(state);
        free(Ls);
    }

    int choices[2][3] = { { 1, 1, 1 }, { 1, 1, 10 } };
    for (int q = 0; q < (IN.pilot ? 0 : 2); q++) {
        se_ladder_par p = { .M = 3, .m = m, .N = NR, .n_l = choices[q], .heavy_type = 0, .print_levels = 0 };
        START;
        se_ladder(&c, &p, L, NULL);
        STOP(q == 0 ? "ladder_1_1_1" : "ladder_1_1_10", NR);
    }
    lprintf("MAIN", 0, "return_value= 0\n");
    se_prod_solver_free(ps);
    finalize_process();
    return 0;
}
