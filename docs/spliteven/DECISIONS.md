# DECISIONS

**D1. Base/branch.** Spec says base `d55ca86`; clone is at `4b32c0cb` on an already-existing `spliteven-auto`. Used as is (spec: code wins). Prototype commits stay in history; the prototype driver is copied to `Disconnected/legacy/` in stage 3.

**D2. Mac C++ toolchain.** HiRep's autosun generator (`Make/Utils/autosun/*.cc`, built with hard-coded `g++`) fails on this Mac: (a) `g++`=Apple clang cannot find `<iostream>` (CLT has no usable libc++ path), (b) `class complex` of autosun is ambiguous with `std::complex` from libc++ (`using namespace std`). Homebrew gcc-14 does not work with SDK 27 (`wchar.h`/`FILE`). Existing files are read-only, so the fix lives **outside the repo**: a `g++` wrapper on `PATH` (scratchpad `shim/g++`): `clang++ -isystem <SDK>/usr/include/c++/v1 -include prelude.h "$@"`, with prelude = the std headers autosun includes + `#define complex autosun_complex`. The C code is built with `cc` (Apple clang 21). Recipe in DEV_NOTES.md. Alternative rejected: editing `main.cc`/`polynomial.h` (read-only rule).

**D3. Gap kernel = spec 3.4 verbatim.** Sink form with `Gamma~^T` on the internal spin index; both solutions smeared (S = G^(2 n_smr)); `(m_s-m_r)` applied after the global sum. Alternatives (prototype 4-spinor form, `Gamma~` untransposed, source smearing) are the failures measured in Appendix A (reproduced in stage 1).

**D4. Gamma~ built numerically** from the spin macros applied to unit rows (as `build_gammas` in Appendix A), including c_ig = -i. No transcribed matrices.

**D5. Solver residual tolerance (P5).** `init_propagator_eo(nm,m,acc)` sets `QMR_par.err2 = 0.5*acc` (calc_prop.c:112). g5QMR stops when `|r|^2 (1+iter) < err2 * |in|^2` per mass (g5QMR_mshift.c:168) and flags failure when the final `|M p|^2/|in|^2 > err2` (:219-221), i.e. a *squared* relative residual of the even-preconditioned system <= 0.5*acc. Runtime assertion in the production wrapper (full operator, plain relative residual): abort if `||D psi - eta||/||eta|| > 10*sqrt(acc)` (spec 5.2). To be validated empirically in T5 (log the measured ratio).

**D6. Git-ignore.** `Disconnected/*` is ignored (except listed files) and `TestProgram/*/*` re-includes only `*.c`, `*.in`, `*.h`: new files in `Disconnected/` (input files, example configs, python) need `git add -f`.

**D7. Complete-basis tests use unit vectors one at a time** (`4*NF*V` of them) through the *same* kernels as production (undiluted-noise form), with the injected CG; the exact reference `L^std` uses the spin-diluted 4-spinor form with HiRep's own `measure_bilinear_loops_4spinorfield` convention (independent code path). Point sources cannot go through `calc_propagator` (P3, verified in the spec).

**D8. Driver output order.** `CORR` lines per config: `Number of noise vector`, one descriptive line, `Output format  [t iGamma iSource Re Im]` (printed by `se_print_corr`), then rows hit-major, then t, then ig. Line counts of both programs are identical (3849 for the 3-cfg x 10-hit example); a tag-switch `[SPLITEVEN]` line is printed before the CORR block (P10).

**D9. Prototype files preserved.** `Disconnected/legacy/compute_loops_spliteven_prototype.c` (old driver) and `Disconnected/legacy/input_file_spliteven_prototype` (Pietro's old, untracked input file, which had the deliverable's name and is overwritten by the example input).

**D10. Level loop order.** Levels outer, hits inner in `se_ladder`; noise draw order therefore differs from a hit-outer order but every sub-hit has independent noise. The production solver re-initialises the propagator on every mass change (P4); measured cost of that: negligible (COST lines: 0.003-0.008 s per sub-hit on 8x4^3).

**D11. Python.** numpy is not in the system `python3` of this Mac; `compare_disc.py` was run with `/Users/pietro/opt/miniforge3/bin/python3` (numpy 2.4.1). Needs only Python 3 + numpy.

**D12. T9 statistics.** 6 configurations gave a chi2 p below the pre-set threshold for C_disc in the smeared case; recorded as FAIL of the 6-cfg run, diagnosed as small-n jackknife (hypothesis), and re-tested with a pre-registered 30-configuration run (T9b) with the same criteria. See TESTPLAN.md.
