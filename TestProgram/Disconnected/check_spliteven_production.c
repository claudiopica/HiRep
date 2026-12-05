/*******************************************************************************
 * T5: production-path identity (calc_propagator, n_smr = 0), per Z2 noise vector:
 *   sum_t L_{rs,8}(t) = <eta, D_r^-1 eta> - <eta, D_s^-1 eta>.
 * Also exercises the residual assertion of se_prod_solve and the
 * production-path standard kernel: sum_t L_{std,8}(t) = <eta,D^-1 eta> with n_smr=0.
 *
 * NOCOMPILE= BC_T_SF_ROTATED || BC_T_SF
 * NOCOMPILE= BC_T_THETA || BC_X_THETA || BC_Y_THETA || BC_Z_THETA
 * NOCOMPILE= WITH_GPU
 *******************************************************************************/
#include "se_test_common.h"

static void src_z2(spinor_field *eta, int level, int hit, int sub, void *ctx) {
    (void)level; (void)hit; (void)sub; (void)ctx;
    z2_spinor_field(eta);
}

int main(int argc, char *argv[]) {
    setup_process(&argc, &argv);
    setup_gauge_fields();
    double csw = 1.0;
#if defined(WITH_CLOVER) || defined(WITH_EXPCLOVER)
    set_csw(&csw);
#endif
    init_BCs(NULL);
    random_u(u_gauge);
    represent_gauge_field();
#ifdef REPR_FUNDAMENTAL
    apply_BCs_on_represented_gauge_field();
#endif
    se_gammas_init();
    lprintf("MAIN", 0, "plaq %f\n", avr_plaquette());

    double acc = 1e-24;
    se_prod_solver *ps = se_prod_solver_new(acc);
    se_ctx c;
    memset(&c, 0, sizeof(c));
    c.solve = se_prod_solve; c.solve_ctx = ps; c.source = src_z2;
    se_ctx_init(&c);

    double pairs[2][2] = { { 0.1, 0.4 }, { 0.05, 0.8 } };
    spinor_field *eta = alloc_spinor_field(1, &glattice), *x = alloc_spinor_field(1, &glattice);
    hr_complex *out = malloc(sizeof(hr_complex) * 16 * GLB_T);
    double worst = 0;
    int bad = 0;
    for (int ip = 0; ip < 2; ip++)
        for (int n = 0; n < 3; n++) {
            double mr = pairs[ip][0], ms = pairs[ip][1];
            z2_spinor_field(eta);
            se_gap_hit(&c, eta, mr, ms, out);
            hr_complex lhs = 0;
            for (int t = 0; t < GLB_T; t++) { lhs += out[8 * GLB_T + t]; }
            se_prod_solve(x, eta, mr, ps);
            hr_complex a = prod_spinor_field(eta, x);
            se_prod_solve(x, eta, ms, ps);
            hr_complex b = prod_spinor_field(eta, x);
            hr_complex rhs = a - b;
            double d = cabs(lhs - rhs) / cabs(rhs);
            /* standard kernel, n_smr=0: sum_t L_std,8 = <eta, D^-1 eta> */
            se_heavy_hit(&c, eta, mr, out);
            hr_complex h = 0;
            for (int t = 0; t < GLB_T; t++) { h += out[8 * GLB_T + t]; }
            double dh = cabs(h - a) / cabs(a);
            lprintf("RES", 0, "pair (%g,%g) noise %d: gap |lhs-rhs|/|rhs| = %.3e (rhs=%.6e%+.3ei)  heavy rel = %.3e\n", mr, ms, n, d,
                    creal(rhs), cimag(rhs), dh);
            if (d > worst) { worst = d; }
            if (dh > worst) { worst = dh; }
            if (d > 1e-9 || dh > 1e-9) { bad++; }
        }
    lprintf("RES", 0, "T5: worst rel dev = %.3e ; max true residual of calc_propagator = %.3e (limit 10*sqrt(acc) = %.1e, sqrt(0.5acc)=%.1e); solves=%ld\n",
            worst, se_prod_solver_maxres(ps), 10 * sqrt(acc), sqrt(0.5 * acc), se_prod_solver_nsolves(ps));
    lprintf("MAIN", 0, "return_value= %d\n", bad);
    se_prod_solver_free(ps);
    finalize_process();
    return bad != 0;
}
