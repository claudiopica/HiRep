/*******************************************************************************
 * T3 + T4: exact gap identity and telescoping closure on a complete basis.
 * Runs se_ladder (same code as production) with an injected CG solver and
 * unit-vector sources; compares with exact L^std from the HiRep 4-spinor
 * contraction on spin-diluted unit vectors.  Case (n_smr, alpha, HYP) from the .in.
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

static void src_basis(spinor_field *eta, int level, int hit, int sub, void *ctx) {
    (void)level; (void)sub; (void)ctx;
    se_test_unit_vector(eta, hit);
}

#define LEN (16 * GLB_T)
/* per-ig check; returns number of failing channels; prints worst deviations */
static int compare(const char *name, const hr_complex *got, const hr_complex *ref, double *worst_rel, double *worst_codd) {
    int bad = 0;
    double scale_max = 0;
    for (int k = 0; k < LEN; k++) { if (cabs(ref[k]) > scale_max) { scale_max = cabs(ref[k]); } }
    for (int ig = 0; ig < 16; ig++) {
        double d = 0, sc = 0;
        for (int t = 0; t < GLB_T; t++) {
            double dd = cabs(got[ig * GLB_T + t] - ref[ig * GLB_T + t]);
            if (dd > d) { d = dd; }
            if (cabs(ref[ig * GLB_T + t]) > sc) { sc = cabs(ref[ig * GLB_T + t]); }
        }
        int nontriv = (ig == 0 || ig == 4 || ig == 8 || ig == 9 || ig == 10 || ig == 11);
        if (d > 1e-9 * sc + 1e-12) {
            bad++;
            lprintf("RES", 0, "FAIL %s ig=%d maxdev=%.3e scale=%.3e\n", name, ig, d, sc);
        }
        if (nontriv) {
            if (sc > 0 && d / sc > *worst_rel) { *worst_rel = d / sc; }
        } else {
            if (d / scale_max > *worst_codd) { *worst_codd = d / scale_max; }
        }
    }
    return bad;
}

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
    lprintf("MAIN", 0, "plaq %f  n_smr=%d alpha=%g HYP=(%g,%g,%g)\n", avr_plaquette(), IN.n_smr, IN.alpha, IN.w0, IN.w1, IN.w2);

    suNg_field *HYP = alloc_suNg_field(&glattice);
    suNf_field *HYP_f = alloc_suNf_field(&glattice);
    double w[3] = { IN.w0, IN.w1, IN.w2 };
    HYP_smearing(HYP, u_gauge, w);
    represent_smeared_field(HYP, HYP_f);

    se_ctx c;
    memset(&c, 0, sizeof(c));
    c.n_smr = IN.n_smr; c.alpha = IN.alpha; c.HYP_f = HYP_f;
    c.solve = se_cg_solve; c.source = src_basis;
    se_ctx_init(&c);

    const int M = 4;
    double m[4] = { 0.1, 0.2, 0.35, 0.6 };
    long NV = 4L * NF * GLB_T * GLB_X * GLB_Y * GLB_Z;
    int nl[4] = { 1, 1, 1, 1 };
    se_ladder_par p = { .M = M, .m = m, .N = (int)NV, .n_l = nl, .heavy_type = 0, .print_levels = 0 };
    hr_complex *L = malloc(sizeof(hr_complex) * NV * LEN);
    hr_complex *Ll = malloc(sizeof(hr_complex) * M * NV * LEN);
    se_ladder(&c, &p, L, Ll);
    lprintf("MAIN", 0, "ladder done: %ld solves, %ld CG iterations\n", c.nsolves, se_cg_iters);

    /* exact L^std at every mass: spin-diluted unit vectors, 4-spinor contraction, source smeared (D^-1 S^2) */
    hr_complex *Lex = calloc((size_t)M * LEN, sizeof(hr_complex));
    spinor_field *src = alloc_spinor_field(4, &glattice), *pr = alloc_spinor_field(4, &glattice);
    long ng = 0;
    for (long g = 0; g < NV / 4; g++) {
        for (int b = 0; b < 4; b++) { se_test_unit_vector(&src[b], 4 * g + b); }
        for (int b = 0; b < 4; b++) { se_smear(&c, &src[b]); }
        for (int k = 0; k < M; k++) {
            for (int b = 0; b < 4; b++) { se_cg_solve(&pr[b], &src[b], m[k], NULL); }
            se_test_contract_4sp(src, pr, Lex + (size_t)k * LEN);
        }
        ng++;
    }
    for (int k = 0; k < M; k++) { global_sum((double *)(Lex + (size_t)k * LEN), 2 * LEN); }
    lprintf("MAIN", 0, "exact reference done (%ld groups)\n", ng);

    /* sanity: se_test_contract_4sp (library Gt) vs HiRep's measure_bilinear_loops_4spinorfield */
    {
        spinor_field *s4 = alloc_spinor_field(4, &glattice), *p4 = alloc_spinor_field(4, &glattice);
        data_storage_array *ret = allocate_data_storage_array(1);
        int idx[4] = { 1, 16, GLB_T, 2 };
        allocate_data_storage_element(ret, 0, 4, idx);
        create_diluted_source_equal_atau(s4, 1);
        for (int b = 0; b < 4; b++) { se_cg_solve(&p4[b], &s4[b], m[0], NULL); }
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
        lprintf("RES", 0, "contract_4sp vs measure_bilinear_loops_4spinorfield: max|diff|=%.3e (scale %.3e)\n", md, sc);
        error(md > 1e-12 * sc + 1e-14, 1, "check_spliteven_exact", "4-spinor reference contraction != HiRep");
    }

    int bad = 0;
    double rel3 = 0, odd3 = 0, rel4 = 0, odd4 = 0;
    hr_complex *sum = malloc(sizeof(hr_complex) * LEN), *ref = malloc(sizeof(hr_complex) * LEN);
    /* T3: each level */
    for (int k = 1; k <= M; k++) {
        memset(sum, 0, sizeof(hr_complex) * LEN);
        for (long i = 0; i < NV; i++)
            for (int j = 0; j < LEN; j++) { sum[j] += Ll[((size_t)(k - 1) * NV + i) * LEN + j]; }
        for (int j = 0; j < LEN; j++) {
            ref[j] = Lex[(size_t)(k - 1) * LEN + j] - (k < M ? Lex[(size_t)k * LEN + j] : 0);
        }
        char nm[64];
        sprintf(nm, "T3 level %d", k);
        bad += compare(nm, sum, ref, &rel3, &odd3);
    }
    /* T4: closure */
    memset(sum, 0, sizeof(hr_complex) * LEN);
    for (long i = 0; i < NV; i++)
        for (int j = 0; j < LEN; j++) { sum[j] += L[i * LEN + j]; }
    bad += compare("T4 closure", sum, Lex, &rel4, &odd4);

    {   /* diagnostic: C-odd channels of the exact L^std_{m_1} */
        double mo = 0, mn = 0;
        for (int ig = 0; ig < 16; ig++)
            for (int t = 0; t < GLB_T; t++) {
                double v = cabs(Lex[ig * GLB_T + t]);
                int nontriv = (ig == 0 || ig == 4 || ig == 8 || ig == 9 || ig == 10 || ig == 11);
                if (nontriv) { if (v > mn) { mn = v; } } else { if (v > mo) { mo = v; } }
            }
        lprintf("RES", 0, "C-odd vanishing: max|Lex(C-odd ig)| / max|Lex(ig 0,4,8,9,10,11)| = %.3e\n", mo / mn);
    }
    lprintf("RES", 0, "T3 (levels 1..%d): max rel dev, non-trivial ig {0,4,8,9,10,11}: %.3e ; C-odd ig, rel to largest: %.3e\n", M, rel3, odd3);
    lprintf("RES", 0, "T4 (closure)      : max rel dev, non-trivial ig {0,4,8,9,10,11}: %.3e ; C-odd ig, rel to largest: %.3e\n", rel4, odd4);
    lprintf("MAIN", 0, "return_value= %d\n", bad);
    finalize_process();
    return bad != 0;
}
