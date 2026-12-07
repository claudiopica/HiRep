# TASK: split-even (frequency-splitting) estimator for disconnected loops in HiRep

You work autonomously, end to end, in this HiRep clone. Read this whole file before you plan anything. It is the full specification: physics, conventions, known pitfalls of this code base, deliverables, tests and the final report.

References used below: **[G]** Giusti, Harris, Nada, Schaefer, arXiv:1903.10447. **[H]** HiRep paper, arXiv:2503.06721. You do not need the PDFs: every formula you need is written here. Fetch them only if something here seems wrong.

Facts tagged **(verified)** were checked on 2026-12-05 by reading this code base (fork `pietro-butti/HiRep`, branch `dev-local-pietro`, HEAD `d55ca86`) and by running a test program on a serial Linux build, SU(2) fundamental, Wilson and clover. That program and its output are in Appendix A. Re-check every verified fact in your clone; if your clone differs, the code wins and you record the difference.

---

## 0. Goal and definition of done

**Who you work for.** Pietro is a lattice field theorist. He is not a HiRep developer, he will not supervise you, and he cannot settle questions about HiRep internals. You make the decisions, you write each one down, and you prove each one with a test.

**Goal.** Build a production program `Disconnected/compute_loops_spliteven.c`. It estimates the disconnected quark loops $L^{(i)}_\Gamma(t)$ at a target bare mass $m_1$ with the frequency-splitting ladder of [G, eq. 6.1], without the hopping expansion:

- the standard estimator at the heaviest mass $m_M$,
- plus split-even estimators [G, eq. 5.8] of the differences $m_k \to m_{k+1}$.

Its main output must be interchangeable with the output of the existing `compute_loops_smeared` (same estimand, same normalisation, same line format), so that any analysis written for one works on the other unchanged.

**Pietro's acceptance test** (on LUMI, after you finish): on the same SU(4), two-index antisymmetric, clover ($c_{sw}=1$) configurations, he will run `compute_loops_smeared` (reference) and `compute_loops_spliteven` at the same target mass and smearing. He will analyse both with the same pipeline and compare the disconnected correlators $C_{\rm disc}(t)$. Everything you build must make that comparison trivial and fair.

**This machine** is Pietro's Mac. Use one core, serial builds (no MPI). Run tests in SU(2) fundamental. The production target (SU(4) 2AS, clover, MPI) can only be compile-checked and smoke-tested here.

**Done means all of:**
1. `compute_loops_spliteven` builds serially for SU(2) FUND (Wilson and clover) and for SU(4) 2AS clover. It runs on the example input in under 5 minutes on one core.
2. **Tier A tests** (T0, T3, T4, T5, T9; section 6) are implemented and pass, or a failure is documented honestly with evidence. T3 and T4 (exactness) are must-pass: without them the work is not done.
3. The user guide (section 5.5) and the comparison script exist and have been exercised on real program output (T9).
4. The final report (section 8) is written.
5. **Tier B tests** (T2, T11, T7, T10, T12, T6, T8; section 6) are run in that order, only while budget remains after items 1-4. A test that was not run is reported as NOT RUN. That is not a failure and not a reason to delay the deliverables.

---

## 1. Hard rules

1. **Existing files are read-only**, with exactly three exceptions:
   - `Make/MkFlags.ini`: you may regenerate it for test builds. First copy it byte-for-byte to `docs/spliteven/MkFlags.ini.orig`. Restore it exactly at the end and check with `cmp`. Never commit it.
   - `Disconnected/compute_loops_spliteven.c`: this is Pietro's old prototype driver. First copy it unchanged to `Disconnected/legacy/compute_loops_spliteven_prototype.c`, then replace it. `build.pl` already has a target with this name, so no build file needs editing.
   - Nothing else. In particular, do not touch `LibHR/Observables/loop_tools.c` (it contains the prototype `measure_loops_spliteven`; leave it, do not call it), `Disconnected/test_spliteven.c`, `Make/build.pl`, any existing header in `Include/`, or the existing tests.

   If the goal truly cannot be reached without editing another existing file, stop that line of work. Record which file and why in `docs/spliteven/DECISIONS.md`, and finish everything independent of it.
2. **Reuse before writing.** Use the existing HiRep routines for inversion (`init_propagator_eo`/`calc_propagator`/`free_propagator_eo`), smearing (the same operator as `compute_loops_smeared`), noise and sources, parallel sums, gauge-field representation, I/O and logging. Write new low-level code only where an existing routine is demonstrably wrong or unusable for this estimator. Record the evidence in `docs/spliteven/DECISIONS.md` (e.g. P1/P2 for the contraction). The only solver you write is the CG on $D^\dagger D$ used as a test fixture (P3); it must never be used in production code.
3. **New code goes in new files only** (section 5). New `.c` files in `LibHR/Observables/` and in `TestProgram/Disconnected/` are picked up automatically by the build's glob (verified).
4. **Never weaken a test.** Write every tolerance, seed and pass criterion into `docs/spliteven/TESTPLAN.md` before you run the test, with a one-line justification. Never loosen a tolerance, change a seed or skip a case after seeing a result. If you believe a test is wrong, prove it (analytically or with an independent computation), record the proof, and then fix the test.
5. **Git.**
   - Run `git status` first and record the base commit hash in `docs/spliteven/progress.md`.
   - Create branch `spliteven-auto` from the current HEAD.
   - Commit after each milestone with explicit paths (`git add <files>`), never `git add -A`.
   - Never stash, reset, clean, rebase, or push.
   - If the working tree has uncommitted changes from Pietro, leave them alone and do not commit them.
6. **Autonomy.** Do not ask Pietro anything; he is not available (the only planned pause is the checkpoint stop of section 7). For every non-obvious choice, write an entry in `docs/spliteven/DECISIONS.md`: the decision, the alternatives, and why. Where the physics could be read two ways, take the reading that an exact test can confirm, and add that test.
7. **Budget.** Each test executable should finish in 10 minutes or less on one core, and the full test suite in about 1 hour or less. Shrink lattices before you shrink statistics.
   - The session has a usage limit. Redirect every build and test log to a file under `docs/spliteven/logs/` and print only the summary lines (`tail`, `grep`). Never paste long logs into the conversation. Do not re-read large files in full: use `grep -n` and line ranges.
8. **Style.** Write concise, formula-driven docs: state formulas with index ranges, not prose. Cite `file:line` for every claim about existing code.

---

## 2. Build and run facts (verified on a Linux serial build; redo on the Mac)

- **Build system.** Ninja, driven by `Make/nj`, which runs `Make/build.pl` to regenerate `build/build.ninja` on every call. Build a target from its directory, e.g.:
  - `cd Disconnected && ../Make/nj compute_loops_smeared`
  - `cd TestProgram/Disconnected && ../../Make/nj check_disc_2`
- **Flags.**
  - SU(2) clover: `perl Make/write_mkflags.pl -f Make/MkFlags.ini -n 2 -r FUND -t A --no-mpi --clover --cc <cc>`. Use `cc` or `clang` on the Mac; check what `cc` is.
  - Wilson: drop `--clover`.
  - SU(4) 2AS: `-n 4 -r 2A`.
  - `-t A` means antiperiodic fermions in time, as in production.
  - Changing flags needs a full rebuild; `rm -rf build` is the safe way.
  - In the fork's HEAD, `MkFlags.ini` is SU(4), `REPR_ANTISYMMETRIC`, `WITH_MPI`, `WITH_CLOVER`, with antiperiodic T. Pietro's local copy may differ; the backup of rule 1 covers either case.
- **Serial builds work on macOS.** The pthread barrier code that broke Pietro's MPI builds on the Mac (`LibHR/Geometry/hr_sendrecv.c`) sits inside `#ifdef WITH_MPI`. Do not try MPI builds on the Mac.
- **Running.**
  - Run as `./prog -i file.in`.
  - All `lprintf` output goes to `out_0`, and `err_0` gets errors, both in the current directory and in **append** mode, so `rm -f out_0 err_0` before every run.
  - Line format is `[TAG][level]text`.
  - A test fails when `main` returns non-zero (e.g. `check_disc_2` returns 0 and takes about 11 s).
  - `NP_T` and the other `NP_*` keys in `.in` files are ignored by serial builds; the `MPI_BLK_*` warnings are harmless.
- **Each new `.c` file** needs the `NOCOMPILE` header lines, as in `LibHR/Observables/loop_tools.c:7-8`. The build parses them.
- **Includes.** `Include/` is on the include path, so use `#include "Observables/spliteven.h"`. `libhr.h` pulls in everything else.
- **Configurations.** To generate gauge configurations here:
  - `PureGauge/suN` (target `suN`) makes quenched heatbath configurations; see `PureGauge/input_file`, and use $\beta \approx 2.3$ for SU(2).
  - `Spectrum/random_cnfg` makes random configurations.
  - Or write your own helper with `random_u()` and `write_gauge_field()`.
  - `read_gauge_field()` applies the boundary conditions itself (`LibHR/IO/archive.c:197-207`).

---

## 3. Physics specification

### 3.1 Notation

- Lattice units. $T$ = `GLB_T`, $V_3$ = `GLB_X`·`GLB_Y`·`GLB_Z`. $d_R$ = `NF`, the dimension of the fermion representation: 2 for SU(2) FUND, 6 for SU(4) 2AS. Write all code for generic `NF`.
- $\langle a,b\rangle_x := \sum_{\alpha=0}^{3}\sum_{c=1}^{d_R} a_{\alpha c}(x)^*\, b_{\alpha c}(x)$.
- **Operator.** $D_m$ is the full HiRep Dirac operator at bare mass $m$: `Dphi(m,·,·)` for Wilson, `Cphi(m,·,·)` for clover. The mass enters as $(4+m)\mathbb 1$ on top of the clover term (`LibHR/Update/Dphi.c`, `Cphi_cpu_`), so for both
  $$D_m = D_0 + m\,\mathbb 1 .$$
  `calc_propagator` inverts exactly this operator: it agrees with an independent CG on `Cphi`/`Dphi` to $2\times10^{-13}$ **(verified)**.
- **Resolvent identity** [G 5.1]:
  $$D_r^{-1}-D_s^{-1}=(m_s-m_r)\,D_r^{-1}D_s^{-1}=(m_s-m_r)\,D_s^{-1}D_r^{-1}.$$
- **$\gamma_5$-hermiticity:** $D_m^\dagger=\gamma_5 D_m\gamma_5$, hence $(D_m^{-1})^\dagger=\gamma_5D_m^{-1}\gamma_5$, for Wilson and clover with real $m$ **(verified to all printed digits)**.
- **Smearing.**
  - $G$ is one step of `gaussian_smearing(out,in,HYP_f,alpha)`: $G=(\mathbb 1+\alpha H)/(1+6\alpha)$, with $H$ the spatial covariant hopping on the links `HYP_f` (`LibHR/Utils/gaussian_smearing.c`).
  - $G$ is Hermitian and acts on colour and space only, so it commutes with every $\Gamma$ and with $\gamma_5$. It is block-diagonal in $t$.
  - `measure_loops_smeared` applies $G$ twice per level, so the smearing operator is $S=G^{2\,n_{smr}}$ (`loop_tools.c:709-718`), and $S=\mathbb 1$ when $n_{smr}=0$.
  - `HYP_f` is built as `HYP_smearing(HYP,u_gauge,weights)` followed by `represent_smeared_field(HYP,HYP_f)` (`loop_tools.c:539-549`). This is always called, even with weights $(0,0,0)$.
- **Noise.** HiRep $Z_2\times Z_2$ noise, entries $(\pm1\pm i)/\sqrt2$, with $E[\eta\eta^\dagger]=\mathbb 1$ (`z2_spinor_field`, `create_z2_volume_source`).
- **Master formula** used throughout: for fixed linear maps $A,B$ and a $4\times4$ spin matrix $M$,
  $$E\big[\langle A\eta,\,M\,B\eta\rangle_x\big]=\mathrm{tr}\big[M\,(BA^\dagger)(x,x)\big].$$

### 3.2 The estimand: HiRep's raw loop convention

$\Gamma$ is applied in different places by different HiRep routines, and the difference matters per channel. Define $\tilde\Gamma_{ig}$ ($ig=0\dots15$) as the $4\times4$ matrix that the macro used for channel $ig$ in `measure_bilinear_loops_4spinorfield` (`loop_tools.c:70-286`, macros in `Include/Core/spin_matrix.h`) applies to the row index of a `suNf_spin_matrix`:
$$(\tilde\Gamma R).c[\beta]=\sum_{\beta'}\tilde\Gamma_{\beta\beta'}R.c[\beta'],$$
multiplied by $c_{ig}=-i$ for $ig\notin\{0,1,2,3,8,12\}$ and $c_{ig}=1$ otherwise (`loop_tools.c:172-182`). From here on, $\tilde\Gamma$ always includes $c_{ig}$. The channel order is that of [H, Table IV]:

| ig | 0 | 1–3 | 4 | 5–7 | 8 | 9–11 | 12 | 13–15 |
|---|---|---|---|---|---|---|---|---|
| $\Gamma$ | $\gamma_5$ | $\gamma_i$ | $-i\gamma_0\gamma_5$ | $-i\gamma_0\gamma_i$ | $\mathbb 1$ | $-i\gamma_5\gamma_i$ | $\gamma_0$ | $-i\gamma_5\gamma_0\gamma_i$ |

Build $\tilde\Gamma$ numerically by applying the macros to unit rows, as `build_gammas()` in Appendix A does, rather than by transcribing matrices.

`measure_bilinear_loops_4spinorfield(prop, source, …)` computes, per timeslice,
$$O_{ig}(t)=\sum_{\vec x}\sum_{\beta,\beta'}\tilde\Gamma_{\beta\beta'}\,\langle \mathrm{source}[\beta],\,\mathrm{prop}[\beta']\rangle_x ,$$
so $\Gamma$ acts on the **dilution index**, which is the spin index of the source. For spin-diluted sources $\mathrm{source}[\beta]_{\alpha c}(x)=\delta_{\alpha\beta}\xi_c(x)$, its expectation is the **estimand of this whole project**:
$$\boxed{\,L^{\rm std}_{ig,m}(t)=\sum_{\vec x}\mathrm{tr}_{\rm spin}\Big[\tilde\Gamma_{ig}^{\,T}\;\mathcal D_m(x,x)\Big],\qquad \mathcal D_m(x,y)=\mathrm{tr}_{\rm colour}\big[(D_m^{-1}S^2)(x,y)\big]\,}$$
Note the transpose. Two equivalent forms hold per timeslice, because $S$ is block-diagonal in $t$ and commutes with $\Gamma$:
$$\sum_{\vec x}\mathrm{tr}[\tilde\Gamma^T(D^{-1}S^2)(x,x)]=\sum_{\vec x}\mathrm{tr}[\tilde\Gamma^T(SD^{-1}S)(x,x)].$$
This is the "$L_\Gamma(t_0)=\sum_{\vec x}\mathrm{tr}[\Gamma S(x,x)]$" of [H eq. 100], with no volume factor.

**(verified)**
- A re-implementation of the double sum above equals the real `measure_bilinear_loops_4spinorfield` to $10^{-16}$.
- On a complete basis, the internal-spin contraction with $\tilde\Gamma^T$ reproduces it for all 16 channels to $10^{-13}$.
- With $\tilde\Gamma$ untransposed it fails for $ig=4$ and $ig=10$, whose matrices are antisymmetric.

Consequences:

- `measure_bilinear_loops_spinorfield`, used by `source_type 0`, applies $\Gamma$ inside the spinor without the transpose, so its loops have the opposite sign for antisymmetric $\tilde\Gamma$. Products $L\cdot L$ of one channel are unaffected. Your code must use the 4-spinor convention above everywhere.
- In this convention, per configuration, $L_0$ and $L_8$ are real, while $L_4$ and $L_{9,10,11}$ are purely imaginary (from $\gamma_5$-hermiticity, verified). So analyses must use complex products.
- **Channels that vanish exactly per configuration.** In SU(2) fundamental (pseudo-real) the C-odd loops $ig\in\{1,2,3,5,6,7,12,13,14,15\}$ vanish exactly on every configuration (observed, $\sim10^{-14}$). The same is expected for SU(4) 2AS (real); confirm it in T11 if it is run, otherwise state that it is unverified. Non-trivial channels per configuration are $ig\in\{0,4,8,9,10,11\}$. Every test needing a signal must use these channels; the others are checked for being 0.

### 3.3 Standard estimator (the heavy level)

Two implementations; you must provide (a) and may provide (b).

**(a) `heavy_source_type = 0`, the default.** Undiluted $Z_2\times Z_2$ volume noise $\eta$, one solve per sub-hit, all $t$ at once:
$$L^{(i)}_{\rm std,ig,m}(t)=\sum_{\vec x}\big\langle S\eta,\;\tilde\Gamma^T_{ig}\,D_m^{-1}S\eta\big\rangle_x$$
Here $\tilde\Gamma^T$ acts on the internal spin index; $\tilde\Gamma$ already contains $c_{ig}$ (as in Appendix A). By the master formula $E=L^{\rm std}$. You may smear at the sink instead, $\langle\eta,\tilde\Gamma^T SD^{-1}S\eta\rangle$; it is equivalent per timeslice. Do **not** use `measure_loops_smeared(source_type 0)`: see P7 and the sign issue in 3.2.

**(b) `heavy_source_type = 6`.** Exactly the reference code path of `compute_loops_smeared`: time and spin dilution (`create_diluted_source_equal_atau`), source smearing, `calc_propagator(…,4)`, and `measure_bilinear_loops_4spinorfield(prop, source, k, tau, -1, -1, …)`. Each hit costs $4T$ solves and gives one row per $t=\tau$. It is the safest choice (bit-identical to the reference) but expensive. You may call `measure_loops_smeared(…, source_type 6, …, STORE, &ret)` (see P4, P7, P10).

### 3.4 Split-even gap estimator ([G 5.8], adapted to HiRep)

Let $r$ be the lighter and $s$ the heavier mass ($m_r<m_s$), and $\eta$ undiluted $Z_2\times Z_2$ volume noise. Build
$$\mathrm{left}=S\,\gamma_5D_r^{-1}\gamma_5\,\eta\quad(\text{one solve at }m_r\text{ on }\gamma_5\eta),\qquad \mathrm{right}=S\,D_s^{-1}\eta\quad(\text{one solve at }m_s\text{ on }\eta),$$
$$\boxed{\,L^{(i)}_{rs,ig}(t)=(m_s-m_r)\sum_{\vec x}\big\langle \mathrm{left},\;\tilde\Gamma^T_{ig}\,\mathrm{right}\big\rangle_x\,}$$
Again $\tilde\Gamma^T$ acts on the internal spin index of the spinor at the sink $x$ ($\tilde\Gamma$ includes $c_{ig}$).

Proof of the expectation. With $A=S\gamma_5D_r^{-1}\gamma_5$ we have $A^\dagger=D_r^{-1}S$, and with $B=SD_s^{-1}$ we have $BA^\dagger=SD_s^{-1}D_r^{-1}S$. Hence
$$E[L_{rs}(t)]=(m_s-m_r)\sum_{\vec x}\mathrm{tr}[\tilde\Gamma^T(SD_r^{-1}D_s^{-1}S)(x,x)]=L^{\rm std}_r(t)-L^{\rm std}_s(t).$$
**(verified)** On a complete basis, on a random SU(2) configuration, it is exact to $\le10^{-13}$ for all 16 channels, Wilson and clover, with $n_{smr}=0$ and $n_{smr}=1$.

Rules, each of which a previous attempt got wrong:

- $\Gamma$ sits at the **sink point $x$ where the two propagators meet**, acting on the spinor's own spin index, transposed. It must **not** act on a dilution index. With spin-diluted sources, `measure_bilinear_loops_4spinorfield(right,left,…)` puts $\Gamma$ at the noise point; that is wrong for $\Gamma\ne\mathbb 1$ (P1).
- **Smear the two solutions (sink), never the noise.** Smearing the source gives $\mathrm{tr}[\Gamma D_s^{-1}S^2D_r^{-1}]$, which is not a resolvent product; it is wrong even for $ig=8$ (verified).
- One noise vector gives all $T$ timeslices. Nothing is summed over source timeslices, and there is no $\tau_{src}$ label.
- Apply $(m_s-m_r)$ to the final per-$t$ numbers, after the global sum.
- Optional, only after everything else is done: spin or colour dilution of $\eta=\sum_k\eta_k$ with the diagonal contraction $\sum_k\langle\mathrm{left}_k,\tilde\Gamma^T\mathrm{right}_k\rangle$. Do not implement time dilution for the gaps: it costs $T$ times more, and [G p.11] shows split-even already has one fewer time integral in its variance.
- Cost: 2 solves per sub-hit per gap.
- Variance: split-even removes the $\Gamma$-independent $\langle SPSP\rangle$ term that dominates the standard difference estimator [G 5.7 vs 5.10]. [G] measured a variance reduction of about $10\times$ (S, P) and $\ge100\times$ (V, A, T) at fixed $N_s$.

### 3.5 The ladder ([G 6.1] with no hopping expansion)

Masses $m_1<m_2<\dots<m_M$, with $M\ge2$ and $m_1$ the target mass:
$$L^{(i)}_{ig}(t)=\underbrace{\overline{L}^{(i)}_{{\rm std},ig,m_M}(t)}_{\text{level }M}+\sum_{k=1}^{M-1}\underbrace{\overline{L}^{(i)}_{m_km_{k+1},ig}(t)}_{\text{level }k},\qquad i=0\dots N-1 .$$

- Level $\ell$ uses $n_\ell$ sub-hits per assembled hit, default $n_\ell=1$. $\overline{L}^{(i)}_\ell$ is the mean of level $\ell$'s sub-hits $i\,n_\ell,\dots,(i+1)n_\ell-1$.
- **Every sub-hit of every level draws fresh, independent noise.** Then each assembled $L^{(i)}$ is an independent, unbiased estimate of $L^{\rm std}_{m_1}$ (telescoping), which is what the $i\ne j$ pair analysis needs.
- Cost per assembled hit is $n_M\cdot(\text{solves of the heavy option at }m_M)+\sum_{k<M}2\,n_k\cdot(\text{solves at }m_k,m_{k+1})$. Heavier masses are cheaper to invert.

### 3.6 Downstream analysis (for the user guide and the script)

The analysis is identical for both programs [H 97–103]. For each channel,
$$C_{\rm disc}(t)=\frac{N_f^2}{V_3^2}\,\epsilon_\Gamma\left[\Big\langle \frac1T\sum_{t_0}\frac{1}{N(N-1)}\sum_{i\neq j}L^{(i)}(t_0+t)\,L^{(j)}(t_0)\Big\rangle_{\rm cfg}-\big\langle\overline L\big\rangle_{\rm cfg}^2\right]$$

- $\epsilon_\Gamma=-1$ for $ig=0\dots7$ and $+1$ for $ig=8\dots15$. This is Pietro's validated convention: $\bar\Gamma=\gamma_0\Gamma^\dagger\gamma_0=\epsilon_\Gamma\Gamma$, and the $\gamma_5$ disconnected piece lowers the singlet correlator.
- $\overline L$ is the mean over hits and $t$; time is periodic in $t_0+t$.
- Use complex products; at the end report $\mathrm{Re}\,C$ and check that $|\mathrm{Im}\,C|$ is consistent with 0.
- $i\ne j$ is mandatory, because same-noise products are biased. Pietro prefers explicit pair sums over the $(\sum L)^2-\sum L^2$ identity; both are fine for the script.
- Errors: jackknife over configurations, with the VEV subtraction inside the jackknife.
- $C_{\rm full}=C_{\rm conn}+C_{\rm disc}$, where $C_{\rm conn}$ comes from the SEMWall output, which already includes $1/V_3^2$.
- $N_f$ is a script parameter, default 2.
- The result is independent of the $\tilde\Gamma$ vs $\tilde\Gamma^T$ convention, because both loops carry the same sign.

### 3.7 Free field (for T6)

On $U=\mathbb 1$ with antiperiodic $T$, the analytic loops in exactly this convention are `free_loops()` in `TestProgram/Disconnected/check_disc_5.c` (normalisation `NF/GLB_T`). Only $ig=8$ is non-zero. For a gap, take the analytic difference at the two masses. In REPR_FUNDAMENTAL, call `apply_BCs_on_represented_gauge_field()` after `unit_u()` + `represent_gauge_field()`, as `check_disc_5.c` does.

---

## 4. Pitfalls of this code base (verified unless marked)

- **P1. The prototype is wrong; do not reuse its contraction.**
  - `measure_loops_spliteven` (`loop_tools.c:750-880`) builds spin-diluted left/right fields, contracts them with `measure_bilinear_loops_4spinorfield` ($\Gamma$ on the dilution index, i.e. at the noise point), and smears the source.
  - Measured on a complete basis (Appendix A), per-timeslice errors relative to $L_r-L_s$ are:
    - $ig=0$: 3–13 %
    - $ig=4$: 46–54 %
    - $ig=9,10,11$: 4–25 %
    - $ig=8$ and $\sum_t$: exact (global trace)
  - With smearing it is wrong for all channels.
  - Pietro's earlier validation used only $ig=8$, which is why this went unnoticed.
- **P2.** `measure_bilinear_loops_4spinorfield` with `tau != -1` prints and stores only `t == tau` (`loop_tools.c:96-99`, print loops `:212-265`).
- **P3. Point sources abort the solver.** `calc_propagator` uses g5QMR (Wilson and clover). It aborts the whole program ("g5 norm of the initial guess is zero", `LibHR/Inverters/g5QMR_mshift.c:115`) when the even-preconditioned source has zero $\gamma_5$-norm.
  - That is true for **every unit-vector source on an odd site**, whatever its spin content: each hop gives $w^\dagger(1\mp\gamma_\mu)\gamma_5(1\mp\gamma_\mu)w=w^\dagger\gamma_5(1-\gamma_\mu^2)w=0$. This was verified (it crashed).
  - So complete-basis tests cannot feed unit vectors to `calc_propagator`. Inject an independent solver instead (CG on $D^\dagger D$ with `Dphi`/`Cphi`, Appendix A), and verify the production path with the residual assertion of 5.2, T5 and T9.
  - Production noise sources are unaffected.
- **P4.** `init_propagator_eo(nm, m, acc)` does nothing if the propagator is already initialised (static flag, `LibHR/Observables/calc_prop.c:95-140`). Call `free_propagator_eo()` before changing masses. `measure_loops_smeared` calls init/free itself, so do not hold an initialised propagator across a call to it.
- **P5.** `calc_propagator(psi, eta, ndil)` solves for all masses given to init, with layout `psi[beta*n_masses + i]` (`calc_prop.c:428-450`). A non-zero `psi` is used as the initial guess on both paths, so zero the outputs before solving to get reproducible results. `acc` sets the QMR tolerance (`err2 = 0.5*acc`, squared residual; check the convergence test in `g5QMR_mshift.c` and document it).
- **P6.** Under `WITH_CLOVER`, `calc_propagator_eo` is the same as `calc_propagator` (`calc_prop.c:453-467`): there is no multishift and one solve per mass. Do not spend effort on multishift.
- **P7.** `measure_loops_smeared` frees `source1` unconditionally (`loop_tools.c:741`) but allocates it only for `source_type 6` (`:532-537`). Any other source type is undefined behaviour, and types 0–5 do not smear anyway. The reference must always run with `disc:source_type = 6`; say so in the user guide.
- **P8.** In REPR_FUNDAMENTAL, `represent_gauge_field()` does not apply the fermion BCs (see 3.7). Call `represent_gauge_field()` after every change of `u_gauge`: it also invalidates the clover-term cache (`LibHR/Update/representation.c:92-94`, `LibHR/Update/clover_tools.c:299-310`).
- **P9.** `represent_smeared_field` is defined in `loop_tools.c:35` but declared in no header. Declare it yourself, `extern`, in your new header, so the smearing operator is bit-identical to the reference.
- **P10. Logger cache.**
  - `logger_setlevel(name, v)` on an existing record does not invalidate `lprintf`'s cached level for the last tag used (`LibHR/IO/logger.c:305-320` vs `:479-490`).
  - If you silence `CORR` while calling a HiRep routine that prints `CORR` rows, then after restoring the level, print one line with a different tag before printing `CORR` again.
  - Check empirically that no stray `CORR` rows appear (in T9 via `compare_disc.py`; also T10 if it is run). `logger_map(name, file)` is an alternative.
- **P11.** SU(2) C-odd loops are exactly 0 (3.2). Do not read a zero as success.
- **P12.** Memory on LUMI: one full spinor field on $64\times32^3$ in SU(4) 2AS is about 0.8 GB in total (divided over ranks). Keep only O(10) spinor fields alive per hit; never store fields for all hits.
- **P13. Unchecked.** GPU builds (`WITH_GPU`) are out of scope. Add `NOCOMPILE= WITH_GPU` to the headers of all new `.c` files, so that GPU builds skip them instead of failing. Never let the code silently run on GPU fields.

---

## 5. Deliverables

### 5.1 Files (all new except the replaced driver)

| File | Content |
|---|---|
| `Include/Observables/spliteven.h`, `LibHR/Observables/spliteven.c` | Library: gap kernel, volume-noise standard kernel, contraction in the $\tilde\Gamma^T$ sink form, ladder driver, helpers. Prefix every symbol with `se_` (the prototype name `measure_loops_spliteven` is taken). |
| `Disconnected/compute_loops_spliteven.c` | Production driver (replaces the prototype; copy the old one to `Disconnected/legacy/` first). |
| `Disconnected/input_file_spliteven` | Example input: SU(2), small lattice, under 5 min on one core, plus a commented production block for SU(4) 2AS clover. **Readable by both programs** (5.3). |
| `Disconnected/spliteven_example/` | Two or three tiny quenched SU(2) configurations and their list file, so the example input runs out of the box with both programs. |
| `TestProgram/Disconnected/check_spliteven_*.c` + `.in` | Tests (section 6), returning non-zero on failure. |
| `Disconnected/spliteven_analysis/compare_disc.py` + `README.md` | Parser and analysis (5.6). Python 3, numpy only (matplotlib optional). |
| `scripts/spliteven_tests.sh` | Back up MkFlags, then build and run all spliteven tests for a given flag set (`su2-wilson`, `su2-clover`, `su4-2as-clover`), print a PASS/FAIL table, and restore MkFlags (also on failure: use `trap`). |
| `docs/spliteven/USER_GUIDE.md` | The "how to treat the output" document (5.5). |
| `docs/spliteven/DEV_NOTES.md`, `DECISIONS.md`, `TESTPLAN.md`, `progress.md`, `PLAN.md` | Development record. |

### 5.2 Design requirements

- **The solver and the sources are injectable.** Kernels take a solver callback (e.g. `void (*solve)(spinor_field *out, spinor_field *in, double m, void *ctx)`). Production uses a wrapper around `init_propagator_eo`/`calc_propagator`/`free_propagator_eo`, respecting P4 and P5. Tests may inject the independent CG. Likewise the noise vectors: either they are passed in, or a source callback produces them, so that the ladder function can be run on a complete basis (T4). Production and tests must run the **same** kernel and ladder code; only the solver and the source generator differ.
- **Residual assertion in the production solver wrapper.** After every `calc_propagator` solve, compute the true residual $\lVert D\psi-\eta\rVert/\lVert\eta\rVert$ with the existing operator (`Dphi`/`Cphi`) for each mass, print the maximum under the `[SPLITEVEN]` tag, and abort with a clear message if it exceeds $\sqrt{\text{requested tolerance}}\times 10$ (derive the exact relation from P5 and record it in DECISIONS.md). This is a runtime check in production runs, not a test executable. It replaces a separate solver-vs-CG test.
- **MPI-correct, though untested here.**
  - Loop over local sites; map to global $t$ with `zerocoord[0]`; `global_sum` the per-$t$ arrays.
  - Complete-basis vectors are written only by the rank that owns the site.
  - Use HiRep's per-rank RNG through its noise routines.
  - Do not assume `NP_*=1` anywhere.
- **Generic in `NF` and the representation.** Use the `suNf` types and no hard-coded 2, 3 or 6.
- **Cost logging.** For each configuration and level, print the number of solves and the wall time under a non-`CORR` tag (e.g. `[SPLITEVEN]`). Print solver iteration counts too, if you can get them without editing existing files.

### 5.3 Input keys

Shared keys, read exactly as `compute_loops_smeared` reads them, so that one input file drives both programs:

- `disc:mass` (= $m_1$)
- `disc:precision`
- `disc:csw`
- `disc:n_smr`
- `disc:alpha`
- `disc:configlist`
- `HYP:weight0..2` (defaults 0,0,0)

`disc:nhits` and `disc:source_type` are used only by the reference (`source_type` must be 6).

New keys:

| Key | Meaning |
|---|---|
| `se:masses = m2;m3;...;mM` | heavier masses, strictly ascending, all $> m_1$; $M-1\ge1$ entries |
| `se:nhits = N` | assembled hits per configuration |
| `se:hits_per_level = n1;...;nM` | optional, default all 1; entries $1\dots M-1$ are the gaps $(m_k,m_{k+1})$, entry $M$ is the heavy level |
| `se:heavy_source_type = 0` | 0 (volume noise, default) or 6 (reference path) |
| `se:print_levels = 1` | 1 prints per-level rows (5.4), 0 does not |

Validate every input and fail with a clear `error()` message otherwise.

### 5.4 Output, per configuration

1. **Header lines** (`MAIN` tag), mirroring `compute_loops_smeared`: `Configuration from <file>`, plaquette, the masses, $N$, $n_\ell$, smearing parameters, precision, heavy option.
2. **Per-level rows**, if `se:print_levels=1`, under a dedicated tag such as `[SPLITEVEN]`, never `CORR`: `LEVEL <ell> <hit> <sub> <t> <ig> <Re> <Im>`, preceded by a self-describing header line. Level $\ell=1\dots M-1$ is the gap $(m_\ell,m_{\ell+1})$, already multiplied by $(m_s-m_r)$; level $M$ is the heavy standard estimator. Plus per-level `COST` lines.
3. **The assembled block, line-format-identical to `compute_loops_smeared` with `source_type 6`:**
   - the same `CORR`-tagged lines as the reference, in the same order: the driver's `Number of noise vector : nhits = N`; then the header `Output format  [t iGamma iSource Re Im]` (two spaces, as in `loop_tools.c:196`) before the first row;
   - rows `lprintf("CORR",0,"%i %i %i %3.10e %3.10e \n", t, ig, i, Re, Im)` holding $L^{(i)}_{ig}(t)$ of 3.5, ordered by hit $i$, then $t$, then $ig$.
   - The reference also prints a descriptive `CORR` line ("Time and spin dilution with Gaussian smearing + HYP smearing will be used"). Replace it with one truthful descriptive line, which parsers skip because it is not numeric.
   - No other `CORR` lines, including from any HiRep routine you reuse (P10). `compare_disc.py` (T9) and T10, if run, compare the `CORR`-tagged lines of both programs: the line formats must match exactly.

### 5.5 `docs/spliteven/USER_GUIDE.md` (this is the "how to treat the output" Pietro asked for; required content)

1. What is computed: the formulas of 3.2–3.5 in short, including the convention table: which channels are real, which are imaginary, which vanish in (pseudo)real representations.
2. Build for test (SU(2), Mac) and for production (Pietro's original MkFlags on LUMI, `rm -rf build` first); run commands (`srun … ./compute_loops_spliteven -i input`); `rm out_0`.
3. Input reference (5.3), with a worked example, and how to reuse one input file for the reference run.
4. Output reference (5.4).
   - The key sentence: *"the `[CORR]` block has exactly the meaning, normalisation and format of `compute_loops_smeared` (`source_type 6`): treat it identically, with no summation over source timeslices, no extra factors, and no $\tau_{src}$ column."*
   - Note that Pietro's old prototype output, which needed a sum over $\tau_{src}$, is obsolete.
5. From loops to $C_{\rm disc}$ and $C_{\rm full}$: the formula of 3.6 step by step, with a list of mistakes to avoid (averaging hits before pairing, $i=j$ terms, mixing noise, real-part-only products for $ig=4,9,10,11$).
6. **Comparison recipe** for Pietro's acceptance test: the exact commands, the script invocation, what agreement looks like, and a short "if you see X, it probably means Y" table (for example: disagreement only in $ig=8$ points to the VEV or the mass; a ratio of exactly $-1$ in $ig=4,10$ points to someone using `source_type 0`; agreement in loops but not in $C$ points to the pairing).
7. Choosing masses and hits:
   - Rule of thumb from [G]: FS1 = target plus one mass at $am_q=m-m_c\approx0.1$; FS2 = 5 masses $am_q\approx\{\text{target},0.02,0.06,0.15,0.3\}$, with more sub-hits at the heavy end ($N_s=1,1,2,3$ for the gaps and 10 for the heavy level).
   - The cost model of 3.5, the T8 numbers if T8 was run (otherwise state that the cost model was not measured), and how to estimate $m_c$ (or use $\kappa$) for his ensemble.
8. Limitations and UNVERIFIED items (MPI, GPU, SU(4) statistics).

### 5.6 `compare_disc.py`

- **One parsing function** reads `[CORR]` rows from either program into `L[cfg][hit][ig][t]` (complex), splitting configurations on `Configuration from` lines. Using one function for both outputs proves the formats are compatible.
- A second function reads `[SPLITEVEN] LEVEL` rows.
- **Per configuration:** mean loop and standard error, for each program.
- **Ensemble:** $C_{\rm disc}(t)$ as in 3.6, with jackknife errors; parameters $N_f$, $V_3$ (parse it from `out_0` or pass it as an argument), channels, and $t$ range.
- **Comparison:** per $t$ and channel, $(C_{\rm se}-C_{\rm ref})/\sqrt{\sigma_{\rm se}^2+\sigma_{\rm ref}^2}$, plus $\chi^2$ and its p-value. Treat the two runs as independent; if they share configurations, use the jackknife of the difference.
- **Diagnostics:** variance per hit for each program and each level, cost-normalised.
- `--selftest` mode: synthetic data with known answers.

If Pietro's own scripts (`disc_analysis.py`, `Spectrum.jl`) exist inside the repository or its parent directory, read them, make sure the `[CORR]` block parses with them unchanged, and report the result. Do not modify them.

---

## 6. Tests

Write `docs/spliteven/TESTPLAN.md` first. Default solver precision in exact tests: squared relative residual $\le10^{-24}$ (CG: $\le10^{-26}$). "Exact" tolerance: $\max|\Delta|\le10^{-9}\max|{\rm ref}|+10^{-12}$ per channel group. Appendix A reached $\le2\times10^{-13}$ relative. Run each test in **SU(2) Wilson and SU(2) clover ($c_{sw}=1$)** unless stated.

**Tiers.** Tier A: T0, T3, T4, T5, T9 (always run). Tier B, in this order and only while budget remains: T2, T11, T7, T10, T12, T6, T8. T1 no longer exists (HiRep's solver is reused, not re-tested; see the residual assertion in 5.2). Do not renumber. Use a random configuration (`random_u`) for exactness, and quenched configurations for the statistical tests.

| # | Test | Pass criterion |
|---|---|---|
| T0 | **[A]** Toolchain, as part of the first build step: build SU(2) clover serially, build and run the existing `check_disc_2`. Also build SU(4) 2AS clover (compile only) once the library exists. | Builds; `check_disc_2` returns 0; SU(4) 2AS clover compiles. Exact commands recorded in DEV_NOTES. |
| T1 | *Removed.* See the residual assertion in 5.2; the solver path is exercised by T5 and T9. | - |
| T2 | **[B]** Convention lock: (a) your 4-spinor contraction vs `measure_bilinear_loops_4spinorfield` (STORE) on time+spin diluted $Z_2$ sources; (b) if heavy option 6 exists: per-hit equality with `measure_loops_smeared(source_type 6)` for the same RNG seed, $n_{smr}\in\{0,2\}$, HYP weights e.g. (0.75, 0.6, 0.3). | (a) $\le10^{-13}$ relative; (b) $\le10^{-12}$ relative. |
| T3 | **[A]** **Exact gap identity** on a complete basis ($4\cdot NF\cdot V$ unit vectors, injected CG): $\sum_iL_{rs}[e_i](t)=L^{\rm std}_r(t)-L^{\rm std}_s(t)$ for all 16 $ig$ and all $t$. $L^{\rm std}$ is exact, via the complete basis in the 4-spinor form (spin-diluted unit vectors). Also: the heavy kernel (option 0, and 6 if present) on the complete basis gives $L^{\rm std}_{m_M}$. Cases: $n_{smr}=0$; $n_{smr}=2$, $\alpha=0.3$, non-zero HYP weights. | "Exact" tolerance. Must pass. |
| T4 | **[A]** **Telescoping closure** on the complete basis, $M=4$: $\text{heavy}+\sum\text{gaps}=L^{\rm std}_{m_1}$, through the ladder driver function itself. | "Exact" tolerance. Must pass. |
| T5 | **[A]** Cheap production-path identity, per noise vector with `calc_propagator`, $n_{smr}=0$: $\sum_tL_{rs,8}(t)=\langle\eta,D_r^{-1}\eta\rangle-\langle\eta,D_s^{-1}\eta\rangle$ (volume sum; from $\sum_x\langle\gamma_5D_r^{-1}\gamma_5\eta,D_s^{-1}\eta\rangle_x=\eta^\dagger D_r^{-1}D_s^{-1}\eta$). Also run in SU(4) 2AS if T11 is run. | $\le10^{-9}$ relative. |
| T6 | **[B]** Free field ($U=1$, antiperiodic $T$): ladder on the complete basis vs `free_loops()` at $m_1$ (all 16 channels) and gaps vs analytic differences. | "Exact" tolerance (analytic sums in double precision). |
| T7 | **[B]** Stochastic unbiasedness on one quenched SU(2) configuration (e.g. $8\times4^3$), $N=100$, $M=3$, fixed seed: $z=(\bar L-L_{\rm exact})/\sigma_{\bar L}$ for $ig\in\{0,4,8,9,10,11\}$, all $t$; noise scaling from $N\in\{25,50,100\}$ subsets. Same for the reference estimator as a control. | all $\lvert z\rvert\le4$; $\chi^2$ p-value $\ge10^{-3}$; fitted exponent of $\sigma\propto N^{p}$ in $[-0.65,-0.35]$. |
| T8 | **[B]** Variance and cost report, no pass/fail; reduced version: $M=3$ only, with two choices of $n_\ell$. Same configuration as T7: per-hit variance of $L(t)$ and of $\frac1T\sum_tL(t)$ per channel, for: reference (type 6 at $m_1$), standard volume noise at $m_1$, each gap, heavy (option 0 vs 6), and the full ladder with $M=3$ and two choices of $n_\ell$ (add $M=2,4$ only if cheap). Cost = solves, wall time, iterations. Report the gain at equal cost $=\sigma^2_{\rm ref}c_{\rm ref}/(\sigma^2_{\rm se}c_{\rm se})$. | Table in DEV_NOTES and in the final report. |
| T9 | **[A]** **Rehearsal of Pietro's acceptance test.** 6 quenched SU(2) configurations ($\beta\approx2.3$, $8\times4^3$; more or larger only if cheap). Run `compute_loops_smeared` (`source_type 6`) and `compute_loops_spliteven` with **the same input file**, with and without smearing. Analyse with `compare_disc.py`. If affordable, add exact per-configuration loops (complete basis). | Per-configuration loops agree ($\lvert z\rvert\le4$); $C_{\rm disc}(t)$ agrees for $ig\in\{0,8\}$ at least ($\chi^2$ p $\ge10^{-3}$); script runs end to end. |
| T10 | **[B]** Output: no stray `CORR` rows; the same parser reads both outputs; re-assembling `[SPLITEVEN]` level rows in Python reproduces the `[CORR]` rows. | Agreement to the printed precision ($\le10^{-9}$ relative). |
| T11 | **[B]** SU(4) 2AS clover smoke test (the compile-only build is already in T0): run T5; check that the C-odd channels vanish; run the driver once on a random SU(4) configuration. Do not run T3 in SU(4). | T5 as stated; C-odd channels $\le10^{-10}$ relative to the largest non-zero channel; driver completes. |
| T12 | **[B]** MPI: (a) review checklist (global vs local coordinates, `global_sum`, owner-rank writes, rank-0-only printing) written into DEV_NOTES; (b) if an MPI compiler wrapper exists, compile the new library and driver objects with `-DWITH_MPI` (objects only); else mark UNVERIFIED. | Checklist done; compile clean or UNVERIFIED. |

At the very end:
- run `check_disc_2` once more,
- run `scripts/spliteven_tests.sh` for `su2-wilson` and `su2-clover`; for `su4-2as-clover` only the build (plus T5 if T11 was run),
- restore `Make/MkFlags.ini` (`cmp` with the backup),
- show that `git diff --name-status <base>` lists only `A` entries plus `M Disconnected/compute_loops_spliteven.c`.

---

## 7. Workflow

Work in four stages. **Commit at every sub-milestone** (each kernel written, each test passing), not only at the end of a stage, and update `docs/spliteven/progress.md` (done / failing / next) each time. The session may be cut at any moment by a usage limit; everything committed on branch `spliteven-auto` and every file under `docs/spliteven/` is kept, and a restart must lose at most one step.

**Stage 1: explore, plan, conventions.**
1. **Explore.** Read `Disconnected/compute_loops_smeared.c`, `LibHR/Observables/loop_tools.c`, `calc_prop.c`, `sources.c`, `gaussian_smearing.c`, `check_disc_2.c`/`check_disc_5.c`, `Include/Core/spin_matrix.h`. Re-verify the facts P1-P12 that you rely on.
2. **Plan.** `docs/spliteven/PLAN.md` (files, function signatures, data flow) and `TESTPLAN.md` (tolerances and seeds for the tier A tests): one page each. Commit.
3. **Reproduce Appendix A** in your clone, as a scratch file you delete afterwards, or turn it into `check_spliteven_conventions.c`. If its numbers differ in kind from the table in Appendix A, stop and investigate before writing production code.
4. **T0.** Then write `docs/spliteven/CHECKPOINT_0.md` (at most 15 lines: exact build commands that worked, T0 result, whether Appendix A was reproduced), commit, and stop (see **Stops**).

**Stage 2: core library and exactness.** Implement the library: gap and heavy kernels, the $\tilde\Gamma^T$ contraction, the ladder, the production solver wrapper with the residual assertion, and the injected CG fixture. Then T3, T4, T5. Write `docs/spliteven/CHECKPOINT_1.md` (at most 30 lines): the maximum deviations of T3/T4/T5 per channel group, for Wilson and clover, with and without smearing, plus open problems. Commit.

**Stops.** The session **stops at the end of every stage**: print that stage's CHECKPOINT file (`CHECKPOINT_0.md` after stage 1, `CHECKPOINT_1.md` after stage 2, `CHECKPOINT_2.md` after stage 3; stage 4 ends with the final report), commit, and end the session. Pietro decides each time whether to continue, so he can read the summary and spend budget stage by stage. He restarts you with:
- "Continue": run the next stage;
- "Run stage N": run exactly that stage (after checking that the earlier ones are done in `progress.md`);
- "No stops": run all remaining stages without pausing.
If the launch message already says "No stops", do not stop between stages.

**Stage 3: driver and acceptance rehearsal.** The driver, `input_file_spliteven`, the example configurations, `compare_disc.py`, then T9. Write `docs/spliteven/CHECKPOINT_2.md` (at most 30 lines: the T9 table). Commit.

**Stage 4: documentation, then tier B.** `USER_GUIDE.md`, `DEV_NOTES.md`, the final report (section 8). Then the tier B tests in the order of section 6 while budget remains, each followed by a commit and an update of the final report. Tests not run are listed as NOT RUN.

**When resumed** ("Continue" or "Run stage N"): read `progress.md`, `DECISIONS.md`, the CHECKPOINT files and `git log --oneline` first. Do not redo finished stages. Do not re-read the source files you no longer need.

**When stuck.** If a milestone fails after three genuinely different attempts, record what you learned and continue with independent work. T3 and T4 are the exception: keep debugging them, using Appendix A as the known-good reference.

---

## 8. Final report (`docs/spliteven/FINAL_REPORT.md`, at most 80 lines, then print it)

- Files added or replaced, and exact build and run commands (Mac test; LUMI production).
- **Numbers, not "passed"**, for every test that was run: maximum deviations, z-score ranges, χ² p-values, fitted exponents. List the tier B tests that were not run as NOT RUN.
- The T8 table (variance, cost, gain at equal cost, per channel), if T8 was run.
- The T9 result table (loops and $C_{\rm disc}$, reference vs split-even).
- Decisions taken (one line each, pointing to DECISIONS.md) and deviations from this spec or the papers.
- UNVERIFIED list (MPI execution, GPU, SU(4) statistics, LUMI performance).
- What Pietro must check first on LUMI, as a short ordered list.
- The output of `git diff --name-status <base>` and `cmp Make/MkFlags.ini docs/spliteven/MkFlags.ini.orig`.

---

## Appendix A. Reference verification program (known-good)

**Setup.** Written and run by the planning assistant: serial Linux build, `-n 2 -r FUND -t A --no-mpi`, with and without `--clover`, `gcc`, $4^4$ lattice, `random_u`, seed 4242, $m_r=0.1$, $m_s=0.4$, $c_{sw}=1$, $n_{smr}=1$, $\alpha=0.3$, links `u_gauge_f`. It takes about 2 min on one core.

**What it does.**
- Uses a complete unit-vector basis (spin-diluted groups of 4 per site and colour), solved with its own CG on $D^\dagger D$ (P3).
- Exact $L_r,L_s$ come from the HiRep 4-spinor contraction, which is checked against the real function.
- Compares four split-even contractions against $L_r-L_s$:
  - the prototype form (`proto4sp`: 4-spinor contraction of the spin-diluted left/right fields),
  - the internal-spin form with $\tilde\Gamma^T$,
  - the internal-spin form with $\tilde\Gamma$,
  - the smeared versions (sink-smeared $\tilde\Gamma^T$ form vs the prototype's source smearing).

You may adapt it into a test; it is not production code (the smearing here uses `u_gauge_f`, while production must use `HYP_f`, P9).

**Output, clover build.** Columns: `scale` = $\max_t|L_r-L_s|$; then the max abs deviation of each contraction from $L_r-L_s$. Right block: the same with smearing.
```
calc_propagator vs CG, mass 0.1: |diff|/|x| = 2.181550e-13
calc_propagator vs CG, mass 0.4: |diff|/|x| = 2.294101e-13
g5-hermiticity: -2.275004e+01 -1.507017e+00 vs -2.275004e+01 -1.507017e+00
contract_4sp vs measure_bilinear_loops_4spinorfield: max|diff| = 9.305365e-16 (scale 1.377757e+02)
ig name      scale      proto4sp   int(G^T)   int(G)     | smr scale  int(G^T)sink  proto(src-smear)
 0 g5        3.098e-02  8.423e-04  1.097e-13  1.097e-13  | 7.112e-03  1.805e-14     2.604e-04
 1 g1        2.143e-14  4.246e-04  2.566e-14  1.719e-14  | 2.708e-15  4.531e-15     9.274e-05
 4 -ig0g5    9.136e-03  4.945e-03  3.405e-14  1.827e-02  | 2.089e-03  7.477e-15     1.593e-03
 8 id        9.244e+00  1.776e-13  1.776e-13  1.776e-13  | 1.483e+00  4.774e-14     6.758e-04
 9 -ig5g1    1.383e-02  6.503e-04  3.545e-14  3.545e-14  | 3.826e-03  1.580e-15     3.858e-04
10 -ig5g2    1.527e-02  7.407e-04  4.428e-14  3.053e-02  | 4.491e-03  3.067e-15     4.308e-04
11 -ig5g3    7.365e-03  3.290e-04  5.721e-14  5.721e-14  | 1.817e-03  9.456e-15     4.687e-04
(other ig: scale ~1e-14, i.e. identically zero; proto4sp gives spurious ~1e-4 there)
sum over t of proto4sp equals sum over t of (L_r - L_s) for all ig (global trace is right, local is wrong).
```
The Wilson build gave the same pattern: $\tilde\Gamma^T$ form $\le10^{-13}$; prototype off by 13 % ($ig=0$) and 46 % ($ig=4$); $\tilde\Gamma$ form wrong for $ig=4,10$.

Input file `zz_verify_se.in`:
```
GLB_T = 4
GLB_X = 4
GLB_Y = 4
GLB_Z = 4
NP_T = 1
NP_X = 1
NP_Y = 1
NP_Z = 1
rlx_level = 1
rlx_seed = 4242
N_REP = 1
log:default = 0
log:inverter = -1
```

Source `TestProgram/Disconnected/zz_verify_se.c`:
```c
/*******************************************************************************
 * Scratch verification (not for the user's repo): complete-basis check of
 * split-even contraction conventions against HiRep's 4-spinor loop convention.
 *
 * NOCOMPILE= BC_T_SF_ROTATED || BC_T_SF
 * NOCOMPILE= BC_T_THETA || BC_X_THETA || BC_Y_THETA || BC_Z_THETA
 *******************************************************************************/
#include "libhr.h"
#include <string.h>

static hr_complex Gt[16][4][4]; /* matrix applied by _gX_spinmatrix on the row (dilution) index, times c_Gamma */

static int is_minus_i(int ig) { return !(ig == 0 || ig == 1 || ig == 2 || ig == 3 || ig == 8 || ig == 12); }

static void apply_macro(int ig, suNf_spin_matrix *s, suNf_spin_matrix *r) {
    switch (ig) {
    case 0: { _g5_spinmatrix(*s, *r); } break;
    case 1: { _g1_spinmatrix(*s, *r); } break;
    case 2: { _g2_spinmatrix(*s, *r); } break;
    case 3: { _g3_spinmatrix(*s, *r); } break;
    case 4: { _g5g0_spinmatrix(*s, *r); } break;
    case 5: { _g0g1_spinmatrix(*s, *r); } break;
    case 6: { _g0g2_spinmatrix(*s, *r); } break;
    case 7: { _g0g3_spinmatrix(*s, *r); } break;
    case 8: { *s = *r; } break;
    case 9: { _g5g1_spinmatrix(*s, *r); } break;
    case 10: { _g5g2_spinmatrix(*s, *r); } break;
    case 11: { _g5g3_spinmatrix(*s, *r); } break;
    case 12: { _g0_spinmatrix(*s, *r); } break;
    case 13: { _g5g0g1_spinmatrix(*s, *r); } break;
    case 14: { _g5g0g2_spinmatrix(*s, *r); } break;
    case 15: { _g5g0g3_spinmatrix(*s, *r); } break;
    }
}

static void build_gammas(void) {
    for (int ig = 0; ig < 16; ig++) {
        for (int j = 0; j < 4; j++) {
            suNf_spin_matrix r, s;
            _spinmatrix_zero(r);
            _spinmatrix_zero(s);
            r.c[j].c[0].c[0] = 1.0;
            apply_macro(ig, &s, &r);
            for (int i = 0; i < 4; i++) {
                Gt[ig][i][j] = s.c[i].c[0].c[0] * (is_minus_i(ig) ? -I : 1.0);
            }
        }
    }
}

/* <a,b> over colour for spin components al, be */
static hr_complex cdot(suNf_vector *a, suNf_vector *b) {
    hr_complex r = 0;
    for (int c = 0; c < NF; c++) {
        r += conj(a->c[c]) * b->c[c];
    }
    return r;
}

/* HiRep 4-spinor form: out[ig][t] += sum_{b,b'} Gt[ig][b][b'] <A[b](x), B[b'](x)> */
static void contract_4sp(spinor_field *A, spinor_field *B, hr_complex out[16][64]) {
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
                            for (int al = 0; al < 4; al++) {
                                s += cdot(&pa->c[al], &pb->c[al]);
                            }
                            m[b][bp] = s;
                        }
                    for (int ig = 0; ig < 16; ig++) {
                        hr_complex s = 0;
                        for (int b = 0; b < 4; b++)
                            for (int bp = 0; bp < 4; bp++) {
                                s += Gt[ig][b][bp] * m[b][bp];
                            }
                        out[ig][tg] += s;
                    }
                }
}

/* internal form: out[ig][t] += sum_b sum_{al,al'} conj(A[b]_al) G'[al][al'] B[b]_al' ; transp selects G'=Gt^T */
static void contract_int(spinor_field *A, spinor_field *B, int transp, hr_complex out[16][64]) {
    for (int t = 0; t < T; t++)
        for (int x = 0; x < X; x++)
            for (int y = 0; y < Y; y++)
                for (int z = 0; z < Z; z++) {
                    int ix = ipt(t, x, y, z);
                    int tg = zerocoord[0] + t;
                    hr_complex m[4][4];
                    for (int al = 0; al < 4; al++)
                        for (int alp = 0; alp < 4; alp++) {
                            m[al][alp] = 0;
                        }
                    for (int b = 0; b < 4; b++) {
                        suNf_spinor *pa = _FIELD_AT(&A[b], ix);
                        suNf_spinor *pb = _FIELD_AT(&B[b], ix);
                        for (int al = 0; al < 4; al++)
                            for (int alp = 0; alp < 4; alp++) {
                                m[al][alp] += cdot(&pa->c[al], &pb->c[alp]);
                            }
                    }
                    for (int ig = 0; ig < 16; ig++) {
                        hr_complex s = 0;
                        for (int al = 0; al < 4; al++)
                            for (int alp = 0; alp < 4; alp++) {
                                hr_complex g = transp ? Gt[ig][alp][al] : Gt[ig][al][alp];
                                s += g * m[al][alp];
                            }
                        out[ig][tg] += s;
                    }
                }
}

static void smear4(spinor_field *f, spinor_field *tmp, int n_smr, double alpha) {
    for (int i = 0; i < n_smr; i++)
        for (int b = 0; b < 4; b++) {
            gaussian_smearing(&tmp[b], &f[b], u_gauge_f, alpha);
            gaussian_smearing(&f[b], &tmp[b], u_gauge_f, alpha);
        }
}


static double cg_mass;
static spinor_field *cg_w = NULL; /* work: 5 fields */
static void Dop(spinor_field *out, spinor_field *in) {
#if defined(WITH_CLOVER) || defined(WITH_EXPCLOVER)
    Cphi(cg_mass, out, in);
#else
    Dphi(cg_mass, out, in);
#endif
}
static void Ddag(spinor_field *out, spinor_field *in) {
    g5_spinor_field(&cg_w[4], in);
    Dop(out, &cg_w[4]);
    g5_assign_spinor_field(out);
}
/* x = D_m^{-1} b via CG on normal equations, relative residual^2 < tol2 */
static int cg_solve(spinor_field *x, spinor_field *b, double m, double tol2) {
    if (cg_w == NULL) { cg_w = alloc_spinor_field(5, &glattice); }
    cg_mass = m;
    spinor_field *r = &cg_w[0], *p = &cg_w[1], *Ap = &cg_w[2], *t = &cg_w[3];
    zero_spinor_field(x);
    Ddag(r, b);
    copy_spinor_field(p, r);
    double rr = sqnorm_spinor_field(r), r0 = rr;
    int it = 0;
    while (rr > tol2 * r0 && it < 100000) {
        Dop(t, p);
        Ddag(Ap, t);
        double al = rr / prod_re_spinor_field(p, Ap);
        mul_add_assign_spinor_field(x, al, p);
        mul_add_assign_spinor_field(r, -al, Ap);
        double rn = sqnorm_spinor_field(r);
        lc_spinor_field(t, 1.0, r, rn / rr, p);
        copy_spinor_field(p, t);
        rr = rn;
        it++;
    }
    return it;
}

static double maxdiff(hr_complex a[16][64], hr_complex b[16][64], int ig, double *scale) {
    double d = 0, s = 0;
    for (int t = 0; t < GLB_T; t++) {
        double dd = cabs(a[ig][t] - b[ig][t]);
        if (dd > d) { d = dd; }
        if (cabs(b[ig][t]) > s) { s = cabs(b[ig][t]); }
    }
    *scale = s;
    return d;
}

static hr_complex Lr[16][64], Ls[16][64], SEp[16][64], SEt[16][64], SEn[16][64];
static hr_complex Lrs[16][64], Lss[16][64], SEts[16][64], SEps[16][64];

int main(int argc, char *argv[]) {
    setup_process(&argc, &argv);
    setup_gauge_fields();
    double csw = 1.0;
#if defined(WITH_CLOVER) || defined(WITH_EXPCLOVER)
    set_csw(&csw);
#endif
    init_BCs(NULL);
    random_u(u_gauge);
    represent_gauge_field();
#ifdef REPR_FUNDAMENTAL
    apply_BCs_on_represented_gauge_field();
#endif
    lprintf("MAIN", 0, "plaq %f\n", avr_plaquette());
    build_gammas();

    double m[2] = { 0.1, 0.4 }; /* m_r lighter, m_s heavier */
    double dm = m[1] - m[0];
    int n_smr = 1;
    double alpha = 0.3;
    init_propagator_eo(2, m, 1e-26);

    spinor_field *src = alloc_spinor_field(4, &glattice);
    spinor_field *g5src = alloc_spinor_field(4, &glattice);
    spinor_field *srcs = alloc_spinor_field(4, &glattice);
    spinor_field *g5srcs = alloc_spinor_field(4, &glattice);
    spinor_field *tmp = alloc_spinor_field(4, &glattice);
    spinor_field *P = alloc_spinor_field(8, &glattice); /* D^-1 src  [b*2+i] */
    spinor_field *Q = alloc_spinor_field(8, &glattice); /* D^-1 g5src */
    spinor_field *Ps = alloc_spinor_field(8, &glattice); /* D^-1 smeared src */
    spinor_field *Qs = alloc_spinor_field(8, &glattice); /* D^-1 g5 smeared src */
    spinor_field *pr = alloc_spinor_field(4, &glattice), *ps = alloc_spinor_field(4, &glattice);
    spinor_field *left = alloc_spinor_field(4, &glattice), *right = alloc_spinor_field(4, &glattice);


    {   /* check: calc_propagator and CG invert the same operator (generic noise source) */
        spinor_field *eta = alloc_spinor_field(1, &glattice), *x1 = alloc_spinor_field(2, &glattice), *x2 = alloc_spinor_field(1, &glattice);
        z2_spinor_field(eta);
        zero_spinor_field(&x1[0]); zero_spinor_field(&x1[1]);
        calc_propagator(x1, eta, 1);
        for (int i = 0; i < 2; i++) {
            int it = cg_solve(x2, eta, m[i], 1e-26);
            sub_assign_spinor_field(x2, &x1[i]);
            lprintf("RES", 0, "calc_propagator vs CG, mass %g: |diff|/|x| = %e (cg it %d)\n", m[i], sqrt(sqnorm_spinor_field(x2) / sqnorm_spinor_field(&x1[i])), it);
        }
        /* gamma5-hermiticity of the left field: <g5 D^-1 g5 a, b> = <a, D^-1 b> */
        spinor_field *a = alloc_spinor_field(1, &glattice), *bb = alloc_spinor_field(1, &glattice), *y = alloc_spinor_field(1, &glattice), *w = alloc_spinor_field(1, &glattice);
        z2_spinor_field(a); z2_spinor_field(bb);
        g5_spinor_field(w, a); cg_solve(y, w, m[0], 1e-26); g5_assign_spinor_field(y);
        hr_complex l = prod_spinor_field(y, bb);
        cg_solve(y, bb, m[0], 1e-26);
        hr_complex rr = prod_spinor_field(a, y);
        lprintf("RES", 0, "g5-hermiticity: %e %e vs %e %e\n", creal(l), cimag(l), creal(rr), cimag(rr));
    }

    {   /* check: my contract_4sp == HiRep measure_bilinear_loops_4spinorfield on a time+spin diluted Z2 source */
        spinor_field *s4 = alloc_spinor_field(4, &glattice), *p4 = alloc_spinor_field(8, &glattice), *q4 = alloc_spinor_field(4, &glattice);
        data_storage_array *ret = NULL;
        int idx[4] = { 1, 16, GLB_T, 2 };
        ret = allocate_data_storage_array(1);
        allocate_data_storage_element(ret, 0, 4, idx);
        create_diluted_source_equal_atau(s4, 1);
        for (int i = 0; i < 8; i++) { zero_spinor_field(&p4[i]); }
        calc_propagator(p4, s4, 4);
        for (int b = 0; b < 4; b++) { copy_spinor_field(&q4[b], &p4[b * 2 + 0]); }
        measure_bilinear_loops_4spinorfield(q4, s4, 0, -1, -1, -1, STORE, &ret);
        static hr_complex mine[16][64];
        contract_4sp(s4, q4, mine);
        double md = 0, sc = 0;
        for (int ig = 0; ig < 16; ig++) for (int t = 0; t < GLB_T; t++) {
            int ir[4] = { 0, ig, t, 0 }, ii[4] = { 0, ig, t, 1 };
            hr_complex h = *data_storage_element(ret, 0, ir) + I * *data_storage_element(ret, 0, ii);
            if (cabs(h - mine[ig][t]) > md) md = cabs(h - mine[ig][t]);
            if (cabs(h) > sc) sc = cabs(h);
        }
        lprintf("RES", 0, "contract_4sp vs measure_bilinear_loops_4spinorfield: max|diff| = %e (scale %e)\n", md, sc);
        if (getenv("QUICK")) { finalize_process(); return 0; }
    }
    int ngroups = 0;
    for (int gt = 0; gt < GLB_T; gt++)
        for (int gx = 0; gx < GLB_X; gx++)
            for (int gy = 0; gy < GLB_Y; gy++)
                for (int gz = 0; gz < GLB_Z; gz++)
                    for (int col = 0; col < NF; col++) {
                        for (int b = 0; b < 4; b++) {
                            zero_spinor_field(&src[b]);
                        }
                        int lt = gt - zerocoord[0], lx = gx - zerocoord[1], ly = gy - zerocoord[2], lz = gz - zerocoord[3];
                        if (lt >= 0 && lt < T && lx >= 0 && lx < X && ly >= 0 && ly < Y && lz >= 0 && lz < Z) {
                            int ix = ipt(lt, lx, ly, lz);
                            for (int b = 0; b < 4; b++) {
                                _FIELD_AT(&src[b], ix)->c[b].c[col] = 1.0;
                            }
                        }
                        for (int b = 0; b < 4; b++) {
                            g5_spinor_field(&g5src[b], &src[b]);
                            copy_spinor_field(&srcs[b], &src[b]);
                        }
                        smear4(srcs, tmp, n_smr, alpha);
                        for (int b = 0; b < 4; b++) {
                            g5_spinor_field(&g5srcs[b], &srcs[b]);
                        }
                        for (int i = 0; i < 8; i++) {
                            zero_spinor_field(&P[i]);
                            zero_spinor_field(&Q[i]);
                            zero_spinor_field(&Ps[i]);
                            zero_spinor_field(&Qs[i]);
                        }
                        for (int b = 0; b < 4; b++)
                            for (int i = 0; i < 2; i++) {
                                cg_solve(&P[b * 2 + i], &src[b], m[i], 1e-26);
                                cg_solve(&Q[b * 2 + i], &g5src[b], m[i], 1e-26);
                                cg_solve(&Ps[b * 2 + i], &srcs[b], m[i], 1e-26);
                                cg_solve(&Qs[b * 2 + i], &g5srcs[b], m[i], 1e-26);
                            }

                        /* exact loops, HiRep 4-spinor convention */
                        for (int b = 0; b < 4; b++) {
                            copy_spinor_field(&pr[b], &P[b * 2 + 0]);
                            copy_spinor_field(&ps[b], &P[b * 2 + 1]);
                        }
                        contract_4sp(src, pr, Lr);
                        contract_4sp(src, ps, Ls);
                        /* split-even fields */
                        for (int b = 0; b < 4; b++) {
                            g5_spinor_field(&left[b], &Q[b * 2 + 0]); /* g5 D_r^-1 g5 src */
                            copy_spinor_field(&right[b], &P[b * 2 + 1]); /* D_s^-1 src */
                        }
                        contract_4sp(left, right, SEp); /* prototype: measure_bilinear_loops_4spinorfield(right,left) */
                        contract_int(left, right, 1, SEt);
                        contract_int(left, right, 0, SEn);
                        /* smeared */
                        for (int b = 0; b < 4; b++) {
                            copy_spinor_field(&pr[b], &Ps[b * 2 + 0]);
                            copy_spinor_field(&ps[b], &Ps[b * 2 + 1]);
                        }
                        contract_4sp(srcs, pr, Lrs);
                        contract_4sp(srcs, ps, Lss);
                        /* sink-smeared split-even */
                        smear4(left, tmp, n_smr, alpha);
                        smear4(right, tmp, n_smr, alpha);
                        contract_int(left, right, 1, SEts);
                        /* prototype: source-smeared */
                        for (int b = 0; b < 4; b++) {
                            g5_spinor_field(&left[b], &Qs[b * 2 + 0]);
                            copy_spinor_field(&right[b], &Ps[b * 2 + 1]);
                        }
                        contract_4sp(left, right, SEps);
                        ngroups++;
                    }
    lprintf("MAIN", 0, "groups = %d\n", ngroups);

    /* reference difference */
    static hr_complex dL[16][64], dLs[16][64], a[16][64];
    for (int ig = 0; ig < 16; ig++)
        for (int t = 0; t < GLB_T; t++) {
            dL[ig][t] = Lr[ig][t] - Ls[ig][t];
            dLs[ig][t] = Lrs[ig][t] - Lss[ig][t];
        }
    const char *nm[16] = { "g5", "g1", "g2", "g3", "-ig0g5", "-ig0g1", "-ig0g2", "-ig0g3",
                           "id", "-ig5g1", "-ig5g2", "-ig5g3", "g0", "-ig5g0g1", "-ig5g0g2", "-ig5g0g3" };
    lprintf("RES", 0, "ig name  |Lr-Ls|max  proto4sp  int(G^T)  int(G)  | smeared: |dL|max  int(G^T)sink  proto(src-smear)\n");
    for (int ig = 0; ig < 16; ig++) {
        double sc, scs, d1, d2, d3, d4, d5;
        for (int t = 0; t < GLB_T; t++) {
            a[ig][t] = dm * SEp[ig][t];
        }
        d1 = maxdiff(a, dL, ig, &sc);
        for (int t = 0; t < GLB_T; t++) {
            a[ig][t] = dm * SEt[ig][t];
        }
        d2 = maxdiff(a, dL, ig, &sc);
        for (int t = 0; t < GLB_T; t++) {
            a[ig][t] = dm * SEn[ig][t];
        }
        d3 = maxdiff(a, dL, ig, &sc);
        for (int t = 0; t < GLB_T; t++) {
            a[ig][t] = dm * SEts[ig][t];
        }
        d4 = maxdiff(a, dLs, ig, &scs);
        for (int t = 0; t < GLB_T; t++) {
            a[ig][t] = dm * SEps[ig][t];
        }
        d5 = maxdiff(a, dLs, ig, &scs);
        lprintf("RES", 0, "%2d %-9s %.3e   %.3e  %.3e  %.3e | %.3e  %.3e  %.3e\n", ig, nm[ig], sc, d1, d2, d3, scs, d4, d5);
    }
    /* totals over t for the prototype */
    lprintf("RES", 0, "sum_t check prototype (global trace):\n");
    for (int ig = 0; ig < 16; ig++) {
        hr_complex s1 = 0, s2 = 0;
        for (int t = 0; t < GLB_T; t++) {
            s1 += dm * SEp[ig][t];
            s2 += dL[ig][t];
        }
        lprintf("RES", 0, "%2d  proto %+.6e %+.6e  ref %+.6e %+.6e\n", ig, creal(s1), cimag(s1), creal(s2), cimag(s2));
    }
    free_propagator_eo();
    finalize_process();
    return 0;
}
```