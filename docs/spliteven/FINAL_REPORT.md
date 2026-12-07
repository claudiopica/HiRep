# FINAL REPORT: split-even estimator for disconnected loops (base `4b32c0cb`, branch `spliteven-auto`)

## Bottom line
`compute_loops_spliteven` is built, exact (T3/T4/T6) and format-compatible with `compute_loops_smeared`. **It has not been shown to be cheaper**: in T8 (SU(2) 8x4^3, m=0.1) it beats the reference only in ig 8, and there plain volume noise does as well. Run a variance pilot before production (USER_GUIDE 7).

## Files
Added: `Include/Observables/spliteven.h`, `LibHR/Observables/spliteven.c`; `Disconnected/{input_file_spliteven, legacy/, spliteven_example/, spliteven_analysis/}`; `TestProgram/Disconnected/check_spliteven_{exact,production,convention,stat,free,variance}.*` + `se_test_common.h`; `scripts/{spliteven_tests.sh, mac_shim/}`; `docs/spliteven/`. Replaced: `Disconnected/compute_loops_spliteven.c`.

## Build and run
Mac: `export PATH=$PWD/scripts/mac_shim:$PATH; perl Make/write_mkflags.pl -f Make/MkFlags.ini -n 2 -r FUND -t A --no-mpi --clover --cc cc; rm -rf build; cd Disconnected; ../Make/nj compute_loops_spliteven; rm -f out_0 err_0; ./compute_loops_spliteven -i input_file_spliteven`
LUMI: your SU(4) 2AS clover MPI `MkFlags.ini`; `rm -rf build`; build both targets; `srun ... ./compute_loops_spliteven -i input`. All tests: `SE_MAC_SHIM=1 scripts/spliteven_tests.sh su2-wilson|su2-clover|su4-2as-clover`.

## Tests (final suite: all PASS in the three flag sets; `check_disc_2` rc=0)
| test | result (SU(2) clover unless stated) |
|---|---|
| T0 | SU(2) builds, `check_disc_2` rc=0; SU(4) 2AS clover library, drivers, tests compile |
| T2 | contraction vs HiRep 1e-17 rel; heavy type 6 vs `measure_loops_smeared`: 0 (bit-identical), n_smr 0 and 2 |
| T3 | max rel dev (ig 0,4,8,9-11), no smearing / smearing: clover 1.3e-11 / 5.8e-12; Wilson 1.3e-10 / 1.8e-11. C-odd <= 1.4e-14 |
| T4 | closure: clover 3.2e-12 / 1.5e-12; Wilson 4.2e-11 / 5.4e-12 |
| T5 | worst rel dev 4.9e-13 (Wilson 4.2e-13, SU(4) 1.6e-13); max solver residual 1.5e-13 (abort limit 1e-11) |
| T6 | free field: ig 8 rel dev 5.0e-14; other 15 channels <= 8e-15 |
| T7 | ladder: max abs z 2.81, chi2 96.5/96 (p=0.47), noise exponent -0.485. Reference control: 2.21, 40.2/48 (p=0.78), -0.520 |
| T9 | see below |
| T10 | levels 1;2;3, heavy 0 and 6: reassembled vs `CORR` 4.3e-11 rel; 0 stray `CORR` lines |
| T11 | SU(4) 2AS: C-odd/largest 2.1e-15; exactness on 4x2^3 6.7e-12; driver completes (2 quenched cfgs) |
| T12 | checklist in DEV_NOTES; `mpicc -DWITH_MPI -c` of library and driver clean. Never run in MPI |
| T8 | below (report only). No tier B test left NOT RUN |

## T9: reference vs split-even (N=100 hits each, m1=0.1, masses 0.3;0.6)
| run | per-cfg loops max abs z | C_disc chi2 p: ig0 / ig8 |
|---|---|---|
| 6 cfgs, no smearing | 3.58 | 0.53 / 0.94 |
| 6 cfgs, smearing | 3.17 | **2e-6 / 6e-4: FAILED the pre-set p>=1e-3** |
| 30 cfgs, no smearing (T9b) | 3.75 | 0.57 / 0.57 |
| 30 cfgs, smearing (T9b) | 3.71 | 0.014 / 0.099 |
T9b was registered before running, with unchanged criteria. The 6-cfg failure is consistent with a crude 6-sample jackknife; that explanation is not proven.

## T8: gain at equal wall time over the reference (complex variance of L(t); >1 = split-even cheaper)
| estimator (time per hit) | ig0 | ig4 | ig8 | ig9 | ig10 | ig11 |
|---|---|---|---|---|---|---|
| reference, type 6 (117 ms) | 1 | 1 | 1 | 1 | 1 | 1 |
| volume noise at m1 (3.8 ms) | 0.011 | 0.18 | 73 | 0.075 | 0.080 | 0.083 |
| ladder 1;1;1 (16 ms) | 0.004 | 0.065 | 28 | 0.024 | 0.028 | 0.028 |
| ladder 1;1;10 (44 ms) | 0.010 | 0.18 | 73 | 0.073 | 0.080 | 0.081 |
| heavy type 6, optimal n_l (computed) | 0.093 | 0.78 | 1.6 | 0.44 | 0.49 | 0.49 |
Variances per hit (ig0): reference 9e-4; gaps 0.028, 0.038; heavy volume noise 1.7; heavy type 6 2e-4. The volume-noise heavy level dominates. Extrapolated to T=64 (assumption, not measured) type 6 gives 0.5-2, type 0 gives 580 in ig 8. Full tables: `logs/t8_table.txt`.

## Decisions and deviations (DECISIONS.md)
D1 base differs from spec; D2 Mac `g++` wrapper; D3 sink-smeared Gt^T form; D4 Gt from macros; D5 residual limit 10*sqrt(acc); D6 `Disconnected/*` git-ignored (`add -f`); D7 complete basis via unit vectors; D8 output order; D9 old files in `legacy/`; D10 level-outer loop; D11 numpy from miniforge; D12 T9b.
Also: T3/T4 run as one ladder; heavy type 6 not on the complete basis (point sources abort the solver), covered by T2; a diagnostic line was added to the exact test for T11; no solver iteration counts (needs edits to existing files); optional noise dilution not implemented.

## UNVERIFIED
MPI execution; GPU (excluded from the build); SU(4) statistics; LUMI performance and memory; gain at light mass, large volume; your own analysis scripts (not found).

## Check first on LUMI, in this order
1. Restore your production `MkFlags.ini`, `rm -rf build`, build both programs.
2. One configuration, 1 vs several ranks: `<p>` and solver residual agree; loops agree statistically with the reference.
3. Pilot on a few configurations with `se:print_levels=1`: variance x time per channel; choose masses, `n_l`, heavy type. Stop if there is no gain.
4. Acceptance comparison (USER_GUIDE 6) with >= 30 configurations.

## Repository state
`cmp Make/MkFlags.ini docs/spliteven/MkFlags.ini.orig`: identical. `git diff --name-status 4b32c0cb`: only `A` entries plus `M Disconnected/compute_loops_spliteven.c`. This includes `A SPLITEVEN_TASK.md` and the history of `dev/`, both from commit `6bd491fa` (not made by the task), which also held a test `MkFlags.ini` (restored since).
A bug in the first version of `spliteven_tests.sh` failed to restore `MkFlags.ini`; fixed and re-tested.
