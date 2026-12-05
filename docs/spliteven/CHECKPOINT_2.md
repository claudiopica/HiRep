# CHECKPOINT 2 (end of stage 3)

Added: driver `Disconnected/compute_loops_spliteven.c` (prototype -> `Disconnected/legacy/`), `input_file_spliteven` (one file drives both programs; SU(4) 2AS production block commented), `spliteven_example/` (6 quenched SU(2) cfgs, beta=2.3, 8x4^3; lists; T9 inputs; generator inputs), `spliteven_analysis/compare_disc.py` (+README; `--selftest` PASS). SU(4) 2AS clover: driver + library compile. Example input runs in 1.2 s (3 cfgs x 10 hits; reference 3.8 s). CORR line counts of both programs identical; no stray `CORR` lines (parser check).
Setup T9: SU(2) clover csw=1, m1=0.1, `se:masses=0.3;0.6`, 1 sub-hit per level, N=100 hits both programs, independent noise (seeds 1234/4321), same configs. Wall time: reference 71-76 s, split-even 11-12 s (6 cfgs).

| run | per-cfg loops max abs z (ig 0,4,8,9,10,11; Re,Im; all t; 6 or 30 cfgs) | C_disc chi2 p (t=0..4) ig0 / ig8 | other ig (4,9,10,11) p |
|---|---|---|---|
| T9 6 cfg, no smearing | 3.58 | 0.53 / 0.94 | 0.66, 0.73, 0.44, 0.19 |
| T9 6 cfg, n_smr=2 + HYP | 3.17 | **2.1e-6 / 5.9e-4 (FAIL of the criterion)** | 0.38, 0.30, 0.20, 7e-4 (ig 11) |
| T9b 30 cfg, no smearing | 3.75 | 0.57 / 0.57 | 0.57, 0.94, 0.60, 0.71 |
| T9b 30 cfg, n_smr=2 + HYP | 3.71 | 0.014 / 0.099 | 0.18, 0.49, 0.40, 0.37 |

Reading: loops agree per configuration in all four runs (|z|<=3.75, rms z 0.9-1.2). The 6-cfg smeared C_disc failure is not reproduced at 30 cfgs (T9b was pre-registered in TESTPLAN.md before it was run; criterion unchanged); my diagnosis (Student-t(5) tails of a 6-cfg jackknife; the ig0 failure sat on one t-point with anomalously small error) is consistent with that but not proven. If you want a stricter statement, run the acceptance test with >= 30 configs.
Variance per hit (Re, mean over t), no smearing: reference ig8 11.4, ig0 0.018; split-even ig8 3.4, ig0 6.5 (heavy level dominates: level 3 ig8 3.2, gaps 0.06-0.08). With time-diluted sources the reference has tiny variance in the non-singlet-like channels (ig 0: 100-1000x smaller than split-even at 1 sub-hit per level): the heavy level needs many more sub-hits (spec: n_M ~ 10) and the gain is a T8 question (NOT measured yet).

Open: heavy option 6 and `se:hits_per_level` > 1 are exercised only by the tests of stage 4 (T2b/T10/T8); Pietro's own scripts (`disc_analysis.py`, `Spectrum.jl`) were not found in the repo or its parent; V3 is taken from "Global size" in the log; numpy needs `/Users/pietro/opt/miniforge3/bin/python3` here. `Make/MkFlags.ini` still modified (SU(4)); restore at the end. Logs: `docs/spliteven/logs/t9*`.
