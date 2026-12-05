/*******************************************************************************
 * T2: convention lock.
 * (a) library 4-spinor contraction == HiRep measure_bilinear_loops_4spinorfield (time+spin diluted Z2 source, injected CG)
 * (b) heavy option 6 (se_heavy6) == measure_loops_smeared(source_type 6, STORE), same RNG state, per hit.
 *
 * NOCOMPILE= BC_T_SF_ROTATED || BC_T_SF
 * NOCOMPILE= BC_T_THETA || BC_X_THETA || BC_Y_THETA || BC_Z_THETA
 * NOCOMPILE= WITH_GPU
 *******************************************************************************/
#include "se_test_common.h"

typedef struct {
    int n_smr;
    double alpha, w0, w1, w2;
    input_record_t read[6];
} in_t;
static in_t IN = { .read = { { "n_smr", "se:n_smr = %d", INT_T, &IN.n_smr },
                             { "alpha", "se:alpha = %lf", DOUBLE_T, &IN.alpha },
                             { "w0", "HYP:weight0 = %lf", DOUBLE_T, &IN.w0 },
                             { "w1", "HYP:weight1 = %lf", DOUBLE_T, &IN.w1 },
                             { "w2", "HYP:weight2 = %lf", DOUBLE_T, &IN.w2 },
                             { NULL, NULL, INT_T, NULL } } };

int main(int argc, char *argv[]) {
    setup_process(&argc, &argv);
    setup_gauge_fields();
    IN.n_smr = 0; IN.alpha = 0.3; IN.w0 = IN.w1 = IN.w2 = 0;
    read_input(IN.read, get_input_filename());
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
    const int LEN = 16 * GLB_T;
    int bad = 0;

    /* (a) */
    double ma = 0.1;
    {
        spinor_field *s4 = alloc_spinor_field(4, &glattice), *p4 = alloc_spinor_field(4, &glattice);
        data_storage_array *ret = allocate_data_storage_array(1);
        int idx[4] = { 1, 16, GLB_T, 2 };
        allocate_data_storage_element(ret, 0, 4, idx);
        create_diluted_source_equal_atau(s4, 1);
        for (int b = 0; b < 4; b++) { se_cg_solve(&p4[b], &s4[b], ma, NULL); }
        measure_bilinear_loops_4spinorfield(p4, s4, 0, -1, -1, -1, STORE, &ret);
        hr_complex *mine = calloc(LEN, sizeof(hr_complex));
        se_test_contract_4sp(s4, p4, mine);
        double md = 0, sc = 0;
        for (int ig = 0; ig < 16; ig++)
            for (int t = 0; t < GLB_T; t++) {
                int ir[4] = { 0, ig, t, 0 }, ii[4] = { 0, ig, t, 1 };
                hr_complex h = *data_storage_element(ret, 0, ir) + I * *data_storage_element(ret, 0, ii);
                if (cabs(h - mine[ig * GLB_T + t]) > md) { md = cabs(h - mine[ig * GLB_T + t]); }
                if (cabs(h) > sc) { sc = cabs(h); }
            }
        lprintf("RES", 0, "T2a: contract_4sp vs measure_bilinear_loops_4spinorfield: max|diff|/scale = %.3e\n", md / sc);
        if (md > 1e-13 * sc) { bad++; }
    }

    /* (b) */
    se_prod_solver *ps = se_prod_solver_new(1e-24);
    se_ctx c;
    memset(&c, 0, sizeof(c));
    c.n_smr = IN.n_smr; c.alpha = IN.alpha;
    c.solve = se_prod_solve; c.solve_ctx = ps;
    c.release = (void (*)(void *))se_prod_solver_release;
    c.precision = 1e-24;
    c.HYP_weight[0] = IN.w0; c.HYP_weight[1] = IN.w1; c.HYP_weight[2] = IN.w2;
    se_ctx_init(&c);
    int n = 3;
    hr_complex *A = malloc(sizeof(hr_complex) * n * LEN), *B = malloc(sizeof(hr_complex) * n * LEN);
    int *state = malloc(sizeof(int) * rlxd_size());
    rlxd_get(state);
    se_heavy6(&c, ma, n, A);
    rlxd_reset(state);
    {
        data_storage_array *ret = NULL;
        double mm[1] = { ma }, w[3] = { IN.w0, IN.w1, IN.w2 };
        measure_loops_smeared(mm, n, 0, 1e-24, 6, 0, IN.n_smr, IN.alpha, w, STORE, &ret);
        for (int k = 0; k < n; k++)
            for (int ig = 0; ig < 16; ig++)
                for (int t = 0; t < GLB_T; t++) {
                    int ir[4] = { k, ig, t, 0 }, ii[4] = { k, ig, t, 1 };
                    B[k * LEN + ig * GLB_T + t] = *data_storage_element(ret, 0, ir) + I * *data_storage_element(ret, 0, ii);
                }
    }
    double md = 0, sc = 0;
    for (int k = 0; k < n * LEN; k++) {
        if (cabs(A[k] - B[k]) > md) { md = cabs(A[k] - B[k]); }
        if (cabs(B[k]) > sc) { sc = cabs(B[k]); }
    }
    lprintf("RES", 0, "T2b (n_smr=%d): se_heavy6 vs measure_loops_smeared, %d hits: max|diff|/scale = %.3e (scale %.3e)\n", IN.n_smr, n, md / sc, sc);
    if (!(sc > 0) || md > 1e-12 * sc) { bad++; }
    lprintf("MAIN", 0, "return_value= %d\n", bad);
    se_prod_solver_free(ps);
    finalize_process();
    return bad != 0;
}
