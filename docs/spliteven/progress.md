# progress

- Base commit: `4b32c0cb` ("Minor changes"), branch `spliteven-auto` (already existed at session start, HEAD = base; the spec's `d55ca86` / `dev-local-pietro` differs: the clone holds Pietro's prototype commits `732d4e9b`, `6f7ce979`, `4b32c0cb` on top. Code wins; no conflict found so far).
- Untracked at start (Pietro's, left alone, never committed): `SPLITEVEN_TASK.md` (spec), `dev/`.
- `Make/MkFlags.ini` was tracked and unmodified at start; backup `docs/spliteven/MkFlags.ini.orig` (byte copy). Currently modified by test builds; restore + `cmp` at the end. `Make/MkFlags.ini.bak` (created by write_mkflags.pl) is mine: delete at end.

## Stage 1: explore, plan, conventions
- [x] explore (loop_tools.c, calc_prop.c, sources.c, gaussian_smearing.c, check_disc_5.c, g5QMR)
- [x] PLAN.md, TESTPLAN.md, DECISIONS.md (D1-D7)
- [x] Appendix A reproduced (SU(2) clover): same pattern, <=1e-13 for int(G^T); log `logs/appendixA_su2_clover_out.txt`
- [x] T0: SU(2) clover build + `check_disc_2` rc=0 (7 s); SU(4) 2AS clover toolchain build OK (zz_verify_se); full SU(4) build of the new library: pending (stage 2)
- [x] CHECKPOINT_0.md

## Stage 2: DONE (T3,T4,T5 pass; see CHECKPOINT_1.md)

## Stage 3: DONE (driver, example, compare_disc.py, T9 6cfg: loops PASS, C_disc smeared FAIL; T9b 30cfg PASS; see CHECKPOINT_2.md)

## Next
Stage 4: USER_GUIDE, DEV_NOTES, FINAL_REPORT, scripts/spliteven_tests.sh, tier B tests (T2,T11,T7,T10,T12,T6,T8).

## Stage 4: DONE (2026-12-07)
USER_GUIDE, DEV_NOTES, FINAL_REPORT, test script; tier B T2, T11, T7, T10, T12, T6, T8 all run (T8 first, at Pietro's request). Final suite PASS, `check_disc_2` rc=0, MkFlags.ini restored. Next: nothing; branch not pushed.
