/*******************************************************************************
 * T6: free field (U = 1, antiperiodic T).  se_ladder on a complete basis
 * (injected CG, n_smr = 0) vs analytic loops: ladder closure vs L(m_1), each
 * level vs L(m_k) - L(m_{k+1}), heavy level vs L(m_M).
 * Analytic formula as free_loops() of check_disc_5.c: the sin terms cancel by
 * momentum symmetry and only tr Gamma != 0 (ig = 8) survives:
 *   L_8(t) = 4 NF/GLB_T sum_k (m + 4 - sum_mu cos p_mu) / den(p),  others 0.
 *
 * NOCOMPILE= BC_T_SF_ROTATED || BC_T_SF
 * NOCOMPILE= BC_T_THETA || BC_X_THETA || BC_Y_THETA || BC_Z_THETA
 * NOCOMPILE= WITH_GPU
 * NOCOMPILE= BC_X_ANTIPERIODIC || BC_Y_ANTIPERIODIC || BC_Z_ANTIPERIODIC
 *******************************************************************************/
#include "se_test_common.h"

static double free_loop8(double m) {
    double A = 0;
    int L[4] = { GLB_T, GLB_X, GLB_Y, GLB_Z };
    double sigma[4] = { 0, 0, 0, 0 };
#ifdef BC_T_ANTIPERIODIC
    sigma[0] = .5;
#endif
    for (int k0 = 0; k0 < L[0]; k0++)
        for (int k1 = 0; k1 < L[1]; k1++)
            for (int k2 = 0; k2 < L[2]; k2++)
                for (int k3 = 0; k3 < L[3]; k3++) {
                    int k[4] = { k0, k1, k2, k3 };
                    double w = m + 4.0, s2 = 0;
                    for (int mu = 0; mu < 4; mu++) {
                        double p = 2.0 * M_PI * (k[mu] + sigma[mu]) / L[mu];
                        w -= cos(p);
                        s2 += sin(p) * sin(p);
                    }
                    A += w / (w * w + s2);
                }
    return 4.0 * NF * A / GLB_T;
}

static void src_basis(spinor_field *eta, int level, int hit, int sub, void *ctx) {
    (void)level; (void)sub; (void)ctx;
    se_test_unit_vector(eta, hit);
}

int main(int argc, char *argv[]) {
    setup_process(&argc, &argv);
    setup_gauge_fields();
    double csw = 1.0;
#if defined(WITH_CLOVER) || defined(WITH_EXPCLOVER)
    set_csw(&csw);
#endif
    init_BCs(NULL);
    unit_u(u_gauge);
    represent_gauge_field();
#ifdef REPR_FUNDAMENTAL
    apply_BCs_on_represented_gauge_field();
#endif
    se_gammas_init();
    const int LEN = 16 * GLB_T, M = 4;
    double m[4] = { 0.1, 0.2, 0.35, 0.6 };
    se_ctx c;
    memset(&c, 0, sizeof(c));
    c.solve = se_cg_solve; c.source = src_basis;
    se_ctx_init(&c);
    long NV = 4L * NF * GLB_T * GLB_X * GLB_Y * GLB_Z;
    int nl[4] = { 1, 1, 1, 1 };
    se_ladder_par p = { .M = M, .m = m, .N = (int)NV, .n_l = nl, .heavy_type = 0, .print_levels = 0 };
    hr_complex *L = malloc(sizeof(hr_complex) * NV * LEN), *Ll = malloc(sizeof(hr_complex) * M * NV * LEN);
    se_ladder(&c, &p, L, Ll);

    int bad = 0;
    double worst8 = 0, worst0 = 0;
    for (int k = 0; k <= M; k++) { /* k = 0: closure; k = 1..M: levels */
        double ex8 = (k == 0) ? free_loop8(m[0]) : free_loop8(m[k - 1]) - (k < M ? free_loop8(m[k]) : 0);
        const hr_complex *src = (k == 0) ? L : Ll + (size_t)(k - 1) * NV * LEN;
        for (int ig = 0; ig < 16; ig++)
            for (int t = 0; t < GLB_T; t++) {
                hr_complex s = 0;
                for (long i = 0; i < NV; i++) { s += src[i * LEN + ig * GLB_T + t]; }
                double ref = (ig == 8) ? ex8 : 0;
                double d = cabs(s - ref);
                if (ig == 8) { if (d / fabs(ref) > worst8) { worst8 = d / fabs(ref); } } else { if (d > worst0) { worst0 = d; } }
                if (d > 1e-9 * fabs(ref) + 1e-12) { bad++; }
            }
        lprintf("RES", 0, "analytic L_8(t) for %s: %.12e\n", k == 0 ? "closure at m1" : (k < M ? "gap level" : "heavy level"), ex8);
    }
    lprintf("RES", 0, "T6: max rel dev ig=8 = %.3e ; max |value| in the 15 zero channels = %.3e ; failing entries %d\n", worst8, worst0, bad);
    lprintf("MAIN", 0, "return_value= %d\n", bad);
    finalize_process();
    return bad != 0;
}
