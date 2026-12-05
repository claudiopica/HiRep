# TESTPLAN (written before any test is run; never loosen after seeing results)

Common: "exact" tol = `max|d| <= 1e-9 * max|ref| + 1e-12` per channel (per ig, all t). Injected CG tol (rel^2) 1e-26; production solver acc 1e-24. Random config: `random_u`, `rlx_level=1`, `rlx_seed=4242`, lattice 4^4 (T=4,X=Y=Z=4), antiperiodic T, `csw=1`. Each case run for SU(2) FUND Wilson and clover. Masses m_r,m_s = 0.1, 0.4 (T3); ladder M=4 masses {0.1,0.2,0.35,0.6} (T4). Smearing: A: n_smr=0; B: n_smr=2, alpha=0.3, HYP weights (0.75,0.6,0.3). (Spec values; justification: Appendix A used the same family and passed at 2e-13.)

| test | what | seeds | pass criterion | justification |
|---|---|---|---|---|
| T0 | build SU(2) clover, run `check_disc_2`; SU(4) 2AS clover compile of library+driver | - | builds, rc=0 | spec |
| T3 | complete basis (2048 unit vectors on 4^4 SU(2)): sum_i `se_gap_hit` == `L_r - L_s` (4-spinor exact form via spin-diluted unit vectors, HiRep-convention contraction); heavy option 0 == `L_m`. All 16 ig, all t, smear A and B | none (deterministic) | exact tol; also the 10 C-odd ig must be <=1e-12*scale_max | spec 3 |
| T4 | complete basis, M=4 via `se_ladder` (n_l=1, N=2048): sum_i L^(i) == `L_{m1}` exact | none | exact tol, smear A and B | spec 3 |
| T5 | production path: for 3 Z2 noise vectors (`rlx_seed 4242`), m=(0.1,0.4) and (0.05,0.8): `sum_t L_{rs,8}(t)` vs `<eta,D_r^-1 eta> - <eta,D_s^-1 eta>` (calc_propagator, acc=1e-24, n_smr=0) | 4242 | rel diff <= 1e-9 (complex, re and im) | spec; solver residual ~1e-12 |
| T9 | acceptance rehearsal, see stage 3: 6 SU(2) quenched cfgs beta=2.3, 8x4^3 | cfg seeds 101..106 | per-cfg loops |z|<=4; C_disc ig 0,8 chi2 p>=1e-3 | spec |

Budget: each executable <= 10 min on one core.
