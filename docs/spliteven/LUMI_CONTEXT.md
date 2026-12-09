# Context for the LUMI session: split-even pilot

Read this whole file before doing anything. Your user will then give you instructions. This file is background, not a task list. Where it says "ask the user", ask: do not guess ensemble parameters.

## 1. Situation in four sentences

The branch `spliteven-auto` of the user's HiRep fork adds `compute_loops_spliteven`, a split-even (frequency-splitting) estimator of disconnected quark loops after Giusti, Harris, Nada, Schaefer, arXiv:1903.10447. It is implemented, exact on small lattices, and has produced no cost gain so far on an 8×4³ quenched SU(2) test with heavy-ish quarks (the 8×4³ numbers are in section 7). Everything about MPI, SU(4) statistics, light quarks, large volume and LUMI performance is untested. The user wants a first real measurement on LUMI for a group meeting on **Friday 2026-12-11**, so a small, quickly obtained, honest result is the goal, not a complete study.

## 2. The one question to answer

At the user's production masses and volume: **for the trace difference L(m1) − L(m2), is the split-even estimator cheaper than (a) plain volume noise and (b) time-and-spin dilution, at equal wall time?**

The paper claims 10–100× or more against plain noise. On 8×4³ we measured about 1× (1.3 per time slice, 1.0 for the time-averaged loop). If LUMI shows roughly 1× at light mass and large volume too, the user should look for a problem in the implementation or setup. If it shows a clear gain against plain noise but not against dilution, that is also a real, reportable result.

## 3. Repository facts

- Remote `origin` = the user's fork `pietro-butti/HiRep`, branch `spliteven-auto`. Work on that branch. Do **not** push, force-push, rewrite history or open pull requests unless the user says so. Do not commit large output files (a single production output log can be hundreds of MB).
- `Make/MkFlags.ini` in the repo is a serial SU(2) test file. **Replace it with the user's production flags** (SU(4), `-r 2A`, MPI, clover, antiperiodic T, CPU only; ask the user for their flags file or the `write_mkflags.pl` options) and never commit that change. Then `rm -rf build`.
- GPU builds are not supported by the new code (it is excluded when `WITH_GPU`). Use the CPU partition and a CPU build.
- Ignore everything macOS-specific: `scripts/mac_shim/` and `SE_MAC_SHIM` are for the user's laptop only. Do not put them on PATH on LUMI.
- `Disconnected/*` is git-ignored in parts (the new files were added with `git add -f`); keep that in mind when adding files there.
- Do not edit existing HiRep files; the new code lives in `LibHR/Observables/spliteven.c`, `Include/Observables/spliteven.h`, `Disconnected/compute_loops_spliteven.c`, `TestProgram/Disconnected/check_spliteven_*.c`, `Disconnected/spliteven_analysis/`, `docs/spliteven/`.
- Docs worth reading, in this order: `docs/spliteven/FINAL_REPORT.md` (status, test results), `docs/spliteven/USER_GUIDE.md` (conventions, input keys, output format, analysis), `docs/spliteven/DEV_NOTES.md` (MPI review checklist). `docs/spliteven/DECISIONS.md` explains deviations.

## 4. What is built and what the tools do

- **Estimand.** Raw HiRep loop convention, per time slice `t` and channel `ig = 0..15`: `L_ig(t) = sum_x tr_spin[Gt_ig^T Dcal_m(x,x)]`, with Gaussian smearing `S = G^(2 n_smr)` and HYP-smeared links, same as `compute_loops_smeared` with `disc:source_type = 6`. Meaningful channels: `ig 0` (γ5), `ig 4` (γ0γ5), `ig 8` (1), `ig 9–11` (γ5γi). The others vanish in (pseudo)real representations (2AS SU(4) included).
- **Split-even difference** of two masses `m_r < m_s`: one noise vector η, two solves, `(m_s − m_r) · sum_x <S g5 D_r^{-1} g5 η, Gt^T S D_s^{-1} η>`. Unbiased estimator of `L(m_r) − L(m_s)`.
- **Ladder** (`compute_loops_spliteven`): `L(m1) = Σ gaps + heavy level`. Heavy level is plain volume noise (`se:heavy_source_type = 0`) or the reference dilution path (`6`). No hopping-parameter expansion for the heavy term (the paper has one).
- **Masses** are HiRep bare masses (the `m` in `D_m = D_0 + m`), usually negative for production Wilson-clover ensembles. Ask the user for the target mass, the critical mass and the heavier masses.
- **`check_spliteven_variance`** (the tool for the pilot): for one gauge configuration it measures the variance and wall time per hit of several estimators and writes `T8VAR`, `T8MEAN`, `T8COST`, `T8NOISE` lines to `out_0`. With `se:pilot = 1` it runs only the three estimators of the difference `m1 − m2`, each using the **same noise at both masses**:
  - `diff_split_12`: split-even (2 solves per hit),
  - `diff_std_12`: plain volume noise, two solves with the same η,
  - `diff_dil_12`: time-and-spin dilution through `measure_loops_smeared(source_type 6)`, 4T solves per mass per hit (the same random numbers are re-used at both masses by saving and restoring the ranlux state, and the program checks this: `T8NOISE max abs difference after RNG reset` must be `0.000e+00`).
- **`Disconnected/spliteven_analysis/diff_pilot.py out_0 [more outputs]`** turns those lines into gains (variance × time of the baseline over variance × time of split-even; above 1 means split-even is cheaper), per channel, per time slice and time-averaged, and checks that the three estimators agree on the mean.

## 5. Input file for the pilot

All keys except those marked "(new)" existed before. Defaults of the new keys reproduce the old 8×4³ behaviour, so existing input files still work.

```
GLB_T = 64            // production values; ask the user
GLB_X = 32
GLB_Y = 32
GLB_Z = 32
NP_T = 4              // NP_T*NP_X*NP_Y*NP_Z must equal the number of MPI ranks
NP_X = 1
NP_Y = 1
NP_Z = 1
N_REP = 1
rlx_level = 1
rlx_seed = 1234
log:default = 0
log:inverter = -1
se:cfg = /path/to/gauge_configuration      // one configuration per run
se:m1 = ...           // (new) target bare mass
se:m2 = ...           // (new) heavier mass; paper's rule of thumb: m2 - m1 about 0.1 for the first split
se:m3 = ...           // (new) only used when se:pilot = 0
se:precision = 1e-12  // (new) squared residual scale, as disc:precision (default 1e-24 is for tiny lattices)
se:csw = 1.0          // (new) clover coefficient; use the ensemble's value
se:ns = 100           // (new) hits for split-even and plain noise
se:nr = 8             // (new) hits for dilution; costs 2 masses x 4T solves per hit, so keep it small
se:pilot = 1          // (new) only the three difference estimators
se:n_smr = 2          // Gaussian smearing levels
se:alpha = 0.2
HYP:weight0 = 0.75
HYP:weight1 = 0.6
HYP:weight2 = 0.3
```

Use the smearing and HYP values of the user's production analysis (ask). The solver aborts if the true residual exceeds `10*sqrt(precision)`, so a too-loose precision fails loudly.

## 6. Suggested order of work (the user may override)

1. Get the code on LUMI (`git clone -b spliteven-auto`, or pull), put in the production `MkFlags.ini`, `rm -rf build`, build `check_spliteven_variance` in `TestProgram/Disconnected/` and both drivers in `Disconnected/` (`../Make/nj <targets>`). The new files compile with `-DWITH_MPI` (checked on a laptop with `mpicc`, objects only); the test was compiled for SU(4) 2AS clover with MPI, but nothing has ever been linked or run with MPI, so expect and report first-contact problems rather than hiding them.
2. **Small smoke run** with few hits (e.g. `se:ns = 10`, `se:nr = 1`) on the smallest number of ranks that fit, to get timing and check `T8NOISE = 0` and the solver residual. Extrapolate the time for the real run before submitting it.
3. **MPI consistency**, one configuration: run the same input on 1 (or the fewest) and on several ranks. The plaquette printed by HiRep and the solver residuals must agree; the loops agree only statistically (different noise), e.g. the `T8MEAN` lines within errors.
4. **The pilot**: the real run on 2–3 configurations, then `python3 Disconnected/spliteven_analysis/diff_pilot.py out_cfg1 out_cfg2 ...`. Keep each `out_0` (rename after each run; HiRep appends to `out_0`, so `rm -f out_0 err_0` before every run).
5. If time allows, a second pair (a lighter and a heavier `m2`, or a second mass), because the gain may depend strongly on the mass gap.

## 7. Reference numbers from the laptop test (to compare with, not to trust at scale)

SU(2) fundamental, quenched β = 2.3, 8×4³, clover, masses 0.1 → 0.3 → 0.6, `n_smr = 1`, 6 configurations, geometric mean of the gain at equal wall time, difference `m1 − m2`:

| Split-even compared with | ig 0 | ig 4 | ig 8 | ig 9–11 |
|---|---|---|---|---|
| plain noise, per time slice, complex variance | 1.4 | 1.4 | 1.3 | 1.3–1.4 |
| plain noise, time-averaged loop | 0.95 | 1.0 | 0.91 | 0.95–0.99 |
| dilution, per time slice, complex variance | 0.12 | 0.97 | 22 | 0.45–0.51 |

The three estimators agreed on the mean (216 comparisons, rms z = 1.06). Full-loop ladder versus our diluted reference: gain 0.015 (ig 0), 0.17 (ig 4), 75 (ig 8), 0.08 (ig 9–11); the ladder equals plain volume noise there because the heavy level dominates the variance (about 1.9 against 0.04–0.05 for each difference). Dilution costs 4T solves per hit, so on T = 64 it is 8 times more expensive than on T = 8; if per-slice variances stay the same, the gains against dilution grow accordingly. That extrapolation is untested and is exactly what the LUMI run should settle.

## 8. How to read and report the result

- Report per channel the gain against `std` and against `dil`, for both "L(t)" (single time slice, what the correlator pairing uses) and "time-avg", for the complex variance (what a complex-product analysis sees) and the signal component. Report number of hits and configurations, because few dilution hits give a crude variance; the script prints min–max over configurations when given several.
- Decision guide for the user: gain against `std` near 1 at light mass and large volume: suspicious, look for a problem; clearly above 1 against `std` but below 1 against `dil`: split-even helps a plain-noise workflow, not a diluted one; above 1 against both in the channels the user needs: continue with the full-loop comparison (`compare_disc.py`, USER_GUIDE section 6, at least 30 configurations).
- State plainly what was not run. Never describe an MPI run as validated unless the 1-vs-several-ranks check passed.
- Wall time is for this machine and this solver setup; say which partition, how many ranks, and the solver precision used.

## 9. Pitfalls

- `rm -f out_0 err_0` before each run; HiRep appends.
- `disc:precision` / `se:precision` is a squared residual scale (`err2 = 0.5*precision`), not a plain tolerance.
- The rank decomposition must divide the lattice, and `NP_T*NP_X*NP_Y*NP_Z` must match `srun -n`.
- Use different `rlx_seed` values when comparing two runs that should be independent.
- `compute_loops_smeared` only works with `disc:source_type = 6`; other values free an unallocated field or do not smear.
- Do not trust per-hit signs of the C-odd channels (`ig` 1–3, 5–7, 12–15): they are pure noise.
- The 8×4³ outputs and raw logs are not in the repository (too large); only compact summaries are, under `docs/spliteven/logs/` (for example `t8_diff_6cfg.txt`, the `T8*` lines of the six laptop runs).
