/* Shared fixtures for check_spliteven_*.c (not production code).
 * Independent CG on D^dag D (P3: point sources cannot go through calc_propagator). */
#ifndef SE_TEST_COMMON_H
#define SE_TEST_COMMON_H
#include "libhr.h"
#include "Observables/spliteven.h"
#include <string.h>

static double se_cg_mass;
static spinor_field *se_cg_w = NULL;
static double se_cg_tol2 = 1e-26;
static long se_cg_iters = 0;

static void se_cg_Dop(spinor_field *out, spinor_field *in) {
#if defined(WITH_CLOVER) || defined(WITH_EXPCLOVER)
    Cphi(se_cg_mass, out, in);
#else
    Dphi(se_cg_mass, out, in);
#endif
}
static void se_cg_Ddag(spinor_field *out, spinor_field *in) {
    g5_spinor_field(&se_cg_w[4], in);
    se_cg_Dop(out, &se_cg_w[4]);
    g5_assign_spinor_field(out);
}
/* x = D_m^{-1} b, relative residual^2 < se_cg_tol2 on the normal equations */
static void se_cg_solve(spinor_field *x, spinor_field *b, double m, void *ctx) {
    (void)ctx;
    if (se_cg_w == NULL) { se_cg_w = alloc_spinor_field(5, &glattice); }
    se_cg_mass = m;
    spinor_field *r = &se_cg_w[0], *p = &se_cg_w[1], *Ap = &se_cg_w[2], *t = &se_cg_w[3];
    zero_spinor_field(x);
    se_cg_Ddag(r, b);
    copy_spinor_field(p, r);
    double rr = sqnorm_spinor_field(r), r0 = rr;
    int it = 0;
    while (rr > se_cg_tol2 * r0 && it < 100000) {
        se_cg_Dop(t, p);
        se_cg_Ddag(Ap, t);
        double al = rr / prod_re_spinor_field(p, Ap);
        mul_add_assign_spinor_field(x, al, p);
        mul_add_assign_spinor_field(r, -al, Ap);
        double rn = sqnorm_spinor_field(r);
        lc_spinor_field(t, 1.0, r, rn / rr, p);
        copy_spinor_field(p, t);
        rr = rn;
        it++;
    }
    se_cg_iters += it;
}

/* HiRep 4-spinor contraction, independent of the library's sink form:
 * out[ig][t] += sum_{b,b'} Gt[ig][b][b'] <A[b](x),B[b'](x)>   (loop_tools.c:70-286) */
static void se_test_contract_4sp(spinor_field *A, spinor_field *B, hr_complex *out /*[16*GLB_T]*/) {
    for (int t = 0; t < T; t++)
        for (int x = 0; x < X; x++)
            for (int y = 0; y < Y; y++)
                for (int z = 0; z < Z; z++) {
                    int ix = ipt(t, x, y, z);
                    int tg = zerocoord[0] + t;
                    hr_complex m[4][4];
                    for (int b = 0; b < 4; b++)
                        for (int bp = 0; bp < 4; bp++) {
                            hr_complex s = 0;
                            suNf_spinor *pa = _FIELD_AT(&A[b], ix);
                            suNf_spinor *pb = _FIELD_AT(&B[bp], ix);
                            for (int al = 0; al < 4; al++)
                                for (int c = 0; c < NF; c++) { s += conj(pa->c[al].c[c]) * pb->c[al].c[c]; }
                            m[b][bp] = s;
                        }
                    for (int ig = 0; ig < 16; ig++) {
                        const hr_complex *G = se_gamma_tilde(ig);
                        hr_complex s = 0;
                        for (int b = 0; b < 4; b++)
                            for (int bp = 0; bp < 4; bp++) { s += G[b * 4 + bp] * m[b][bp]; }
                        out[ig * GLB_T + tg] += s;
                    }
                }
}

/* Unit vector number i (global enumeration t,x,y,z,colour,spin); only the owning rank writes. */
static void se_test_unit_vector(spinor_field *eta, long i) {
    zero_spinor_field(eta);
    int spin = i % 4;
    long r = i / 4;
    int col = r % NF;
    r /= NF;
    int gz = r % GLB_Z; r /= GLB_Z;
    int gy = r % GLB_Y; r /= GLB_Y;
    int gx = r % GLB_X; r /= GLB_X;
    int gt = r;
    int lt = gt - zerocoord[0], lx = gx - zerocoord[1], ly = gy - zerocoord[2], lz = gz - zerocoord[3];
    if (lt >= 0 && lt < T && lx >= 0 && lx < X && ly >= 0 && ly < Y && lz >= 0 && lz < Z) {
        _FIELD_AT(eta, ipt(lt, lx, ly, lz))->c[spin].c[col] = 1.0;
    }
}
#endif
