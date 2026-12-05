# DECISIONS

**D1. Base/branch.** Spec says base `d55ca86`; clone is at `4b32c0cb` on an already-existing `spliteven-auto`. Used as is (spec: code wins). Prototype commits stay in history; the prototype driver is copied to `Disconnected/legacy/` in stage 3.

**D2. Mac C++ toolchain.** HiRep's autosun generator (`Make/Utils/autosun/*.cc`, built with hard-coded `g++`) fails on this Mac: (a) `g++`=Apple clang cannot find `<iostream>` (CLT has no usable libc++ path), (b) `class complex` of autosun is ambiguous with `std::complex` from libc++ (`using namespace std`). Homebrew gcc-14 does not work with SDK 27 (`wchar.h`/`FILE`). Existing files are read-only, so the fix lives **outside the repo**: a `g++` wrapper on `PATH` (scratchpad `shim/g++`): `clang++ -isystem <SDK>/usr/include/c++/v1 -include prelude.h "$@"`, with prelude = the std headers autosun includes + `#define complex autosun_complex`. The C code is built with `cc` (Apple clang 21). Recipe in DEV_NOTES.md. Alternative rejected: editing `main.cc`/`polynomial.h` (read-only rule).

**D3. Gap kernel = spec 3.4 verbatim.** Sink form with `Gamma~^T` on the internal spin index; both solutions smeared (S = G^(2 n_smr)); `(m_s-m_r)` applied after the global sum. Alternatives (prototype 4-spinor form, `Gamma~` untransposed, source smearing) are the failures measured in Appendix A (reproduced in stage 1).

**D4. Gamma~ built numerically** from the spin macros applied to unit rows (as `build_gammas` in Appendix A), including c_ig = -i. No transcribed matrices.

**D5. Solver residual tolerance (P5).** `init_propagator_eo(nm,m,acc)` sets `QMR_par.err2 = 0.5*acc` (calc_prop.c:112). g5QMR stops when `|r|^2 (1+iter) < err2 * |in|^2` per mass (g5QMR_mshift.c:168) and flags failure when the final `|M p|^2/|in|^2 > err2` (:219-221), i.e. a *squared* relative residual of the even-preconditioned system <= 0.5*acc. Runtime assertion in the production wrapper (full operator, plain relative residual): abort if `||D psi - eta||/||eta|| > 10*sqrt(acc)` (spec 5.2). To be validated empirically in T5 (log the measured ratio).

**D6. Git-ignore.** `Disconnected/*` is ignored (except listed files) and `TestProgram/*/*` re-includes only `*.c`, `*.in`, `*.h`: new files in `Disconnected/` (input files, example configs, python) need `git add -f`.

**D7. Complete-basis tests use unit vectors one at a time** (`4*NF*V` of them) through the *same* kernels as production (undiluted-noise form), with the injected CG; the exact reference `L^std` uses the spin-diluted 4-spinor form with HiRep's own `measure_bilinear_loops_4spinorfield` convention (independent code path). Point sources cannot go through `calc_propagator` (P3, verified in the spec).
