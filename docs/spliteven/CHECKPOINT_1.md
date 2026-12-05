# CHECKPOINT 1 (end of stage 2)

Library: `Include/Observables/spliteven.h`, `LibHR/Observables/spliteven.c` (gap/heavy kernels, sink contraction `Gt^T`, ladder, heavy option 6 wrapper, production solver with residual assertion). Tests: `TestProgram/Disconnected/check_spliteven_exact.c` (+`_A.in`, `_B.in`, T3+T4 in one ladder run, 4^4, 2048 unit vectors, injected CG 1e-26, M=4 masses {0.1,0.2,0.35,0.6}), `check_spliteven_production.c` (T5), shared `se_test_common.h`.
Case A: n_smr=0. Case B: n_smr=2, alpha=0.3, HYP (0.75,0.6,0.3). Tolerance (TESTPLAN, unchanged): per ig, `max|d| <= 1e-9 max|ref| + 1e-12`.

| build / case | T3 (levels 1-4: 3 gaps + heavy) non-trivial ig {0,4,8,9,10,11}, max rel dev | T3 C-odd ig, rel to largest | T4 closure non-trivial | T4 C-odd | T5 worst rel dev |
|---|---|---|---|---|---|
| SU(2) clover A | 1.3e-11 | 1.4e-14 | 3.2e-12 | 4.8e-16 | 4.9e-13 |
| SU(2) clover B | 5.8e-12 | 1.3e-14 | 1.5e-12 | 1.6e-15 | (n_smr=0 only) |
| SU(2) Wilson A | 1.3e-10 | 8.2e-15 | 4.2e-11 | 2.4e-16 | 4.2e-13 |
| SU(2) Wilson B | 1.8e-11 | 7.1e-15 | 5.4e-12 | 5.6e-16 | |
| SU(4) 2AS clover | compile OK; T3/T4 not run (spec) | | | | 1.6e-13 (extra smoke) |

All PASS (return 0). Each exact run: ~2 min (14336 solves, ~1e6 CG its). Max true residual of `calc_propagator` (acc=1e-24): 1.5e-13 <= sqrt(0.5 acc)=7e-13, so the D5 assertion (10*sqrt(acc)=1e-11) has a 70x margin; first assertion exercised in T5. Also checked in the exact test: library `Gt` 4-spinor contraction == `measure_bilinear_loops_4spinorfield` (1.3e-15 abs, scale 128).
Logs: `docs/spliteven/logs/*su2clover*, *su2wilson*, prod_su4_*`.

Notes / open:
- Wilson A has the largest relative deviation (1.3e-10, a small-signal channel); 10x below tolerance, consistent with CG 1e-26 on small gap values. Not loosened or changed.
- Not yet exercised: heavy option 6 (`se_heavy6`, needs T2b/T9), CORR silencing (P10), `se_print_corr`, residual abort path. Iteration counts of g5QMR are not available without editing existing files (only solves/time logged).
- Negative control (a deliberately wrong contraction must fail T3) not run here; Appendix A already shows prototype/untransposed forms fail.
- Next: stage 3 (driver, input, example configs, `compare_disc.py`, T9). Restart with "Continue".
