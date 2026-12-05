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

## T9 specifics (fixed before the run)
- Configs: `Disconnected/spliteven_example/list_conf6.txt` (6 quenched SU(2), beta=2.3, 8x4^3, Wilson-clover csw=1, antiperiodic T). m_1=0.1, `se:masses=0.3;0.6`, `se:hits_per_level=1;1;1`, precision 1e-24, N=100 hits in both programs (`disc:nhits=se:nhits=100`), `rlx_seed=1234` for the split-even run and 4321 for the reference (independent noise).
- Two cases: `t9_nosmr` (n_smr=0, HYP 0,0,0) and `t9_smr` (n_smr=2, alpha=0.3, HYP 0.75,0.6,0.3). Both programs read the same input file.
- Analysis: `compare_disc.py REF SE --nf 2` (V3 parsed from the log), channels {0,4,8,9,10,11}, t=0..4.
- Pass: per-configuration loop z-scores |z|<=4 for all channels {0,4,8,9,10,11} (Re and Im, all t, all 6 cfgs); C_disc(t) for ig in {0,8}: chi2 p >= 1e-3 (t=0..4); no stray [CORR] lines; script ends without error.
- Justification of N=100: z uses the standard error over hits; with N=10 the Student-t tails make |z|<=4 unreliable.

## T9 result of the 6-configuration run (recorded, criterion NOT changed)
Per-configuration loops: PASS (max|z| 3.58 nosmr, 3.17 smr; limit 4). C_disc: nosmr PASS (p = 0.53, 0.94 for ig 0, 8); **smr FAIL by the criterion above** (ig 0: p=2e-6, ig 8: p=6e-4). Diagnosis (before further runs): with 6 configurations the jackknife of the difference has 5 dof, so z-scores are Student-t(5)-like (heavy tails) and the chi2 of 5 such points is not chi2(5); ig 0 fails at a single point (t=1) where the jackknife error (2e-7) is a factor 4-5 smaller than at neighbouring t. This is a hypothesis; T9b below tests it.

## T9b (pre-registered before running): 30 configurations
Same two input files, configs = the 6 above + 24 new quenched configs (`spliteven_example/gen_ext.in`, seed 77777, n=1..24, not committed, same beta/lattice). Same criteria (loops |z|<=4; C_disc ig {0,8} chi2 p>=1e-3 for t=0..4, difference jackknife over 30 configs). If T9b also fails, it is a real discrepancy: investigate (do not change the criterion).

## Tier B (fixed before running)
- **T2**: `check_spliteven_convention` 4^4 random SU(2), (a) `|diff|/scale <= 1e-13`, (b) `se_heavy6` vs `measure_loops_smeared(6)` same RNG state (`rlxd_get/reset`), 3 hits, `n_smr in {0,2}` (alpha 0.3, HYP 0.75,0.6,0.3): `<= 1e-12` relative.
- **T11** (SU(4) 2AS clover): T5 as stated; the complete-basis `check_spliteven_exact` on a tiny lattice (T=4, X=Y=Z=2: 1536 unit vectors; the spec's "no T3 in SU(4)" is about cost, which is negligible here) with a new diagnostic line `max|Lex C-odd| / max|Lex|` <= 1e-10 for the exact `L^std_{m_1}`; driver run once on a random SU(4) configuration (completes, residual assertion OK).
- **T7**: `check_spliteven_stat`: one quenched SU(2) cfg (`spliteven_example/cnfg..._1`, 8x4^3), exact `L^std_{m_1}` from the complete basis (4*2*256 = 2048 unit vectors, spin-diluted 4-spinor form, no smearing + n_smr=1), then N=100 assembled hits of the M=3 ladder (masses 0.1,0.3,0.6; n_l=1,1,1) with fixed RNG seed 4242; z=(mean-exact)/sigma_mean for ig {0,4,8,9,10,11}, all t: |z|<=4; chi2 of all z (6 ig x 8 t x Re/Im on non-trivially-zero parts) p>=1e-3; scaling: sigma of the mean for N=25,50,100 subsets, fitted exponent in [-0.65,-0.35]. Reference estimator control (type 6) with same N.
- **T10**: no stray `CORR` rows (parser warns), same parser reads both outputs, re-assembling `[SPLITEVEN] LEVEL` rows (weights 1/n_l, sum of levels) reproduces `[CORR]` rows to 1e-9 relative (print precision 1e-10); run with `se:hits_per_level = 1;2;3`, `print_levels=1`, both heavy types.
- **T12**: review checklist + MPI object compile if `mpicc` exists, else UNVERIFIED.
- **T6**: `check_spliteven_free`: free field, ladder on complete basis vs `free_loops()` (check_disc_5) at m_1 and analytic gaps; exact tol.
- **T8**: variance/cost report, no pass/fail.
