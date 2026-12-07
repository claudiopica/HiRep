# USER GUIDE: `compute_loops_spliteven` and how to treat its output

## 1. What is computed
Raw HiRep loop convention ([loop_tools.c:70-286] `measure_bilinear_loops_4spinorfield`), per configuration, hit `i`, time `t`, channel `ig = 0..15`:

    L_ig(t) = sum_x tr_spin[ Gt_ig^T  Dcal_m1(x,x) ],   Dcal_m(x,y) = tr_colour[ (D_m^{-1} S^2)(x,y) ],   S = G^(2 n_smr)

`G = (1 + alpha H)/(1 + 6 alpha)` (spatial covariant hopping on the HYP-smeared links), `D_m` = full Wilson/clover operator at bare mass `m` (`D_m = D_0 + m`), `Gt_ig` = the spin matrix HiRep's macros apply (including the `-i` of ig not in {0,1,2,3,8,12}). Same estimand as `compute_loops_smeared` with `disc:source_type = 6`.

Ladder (`m_1 < m_2 < ... < m_M`, `m_1 = disc:mass`):

    L^(i) = Lstd_{m_M}^(i)  +  sum_{k=1}^{M-1} Lgap_{m_k,m_{k+1}}^(i),   unbiased for Lstd_{m_1}
    Lgap(t) = (m_s - m_r) sum_x < S g5 D_r^{-1} g5 eta , Gt^T S D_s^{-1} eta >_x     (m_r < m_s; eta = Z2xZ2 volume noise)
    Lstd(t) = sum_x < S eta , Gt^T D_m^{-1} S eta >_x                                  (heavy level, `se:heavy_source_type = 0`)

Every sub-hit of every level uses fresh independent noise, so the assembled `L^(i)` are independent unbiased estimates and the `i != j` pair analysis is valid. One noise vector gives all `T` time slices: there is **no source-time label**.

Channel conventions (verified in SU(2) fundamental):
| ig | meaning | per configuration (exact value) | per hit (noise) |
|---|---|---|---|
| 0, 8 | g5, 1 | real | complex |
| 4, 9, 10, 11 | -i g0g5, -i g5 gi | purely imaginary | complex |
| 1-3, 5-7, 12-15 | C-odd | exactly 0 in (pseudo)real representations (verified in SU(2) FUND and, on a 4x2^3 random cfg, SU(4) 2AS) | non-zero noise |
Always use complex products in the analysis. Note that the per-hit values of all channels fluctuate; only their expectation vanishes.

## 2. Build and run
Test (Mac, serial, SU(2)):
```
export PATH=$PWD/scripts/mac_shim:$PATH         # macOS only: g++ wrapper for HiRep's autosun generator (DECISIONS D2)
perl Make/write_mkflags.pl -f Make/MkFlags.ini -n 2 -r FUND -t A --no-mpi --clover --cc cc   # Wilson: drop --clover
rm -rf build; cd Disconnected && ../Make/nj compute_loops_spliteven compute_loops_smeared
rm -f out_0 err_0; ./compute_loops_spliteven -i input_file_spliteven     # 3 cfgs x 10 hits: ~1 s
```
Production (LUMI): restore your own `Make/MkFlags.ini` (SU(4), `-r 2A`, MPI, clover, antiperiodic T), `rm -rf build`, build the same targets, then `srun ... ./compute_loops_spliteven -i input_file`. Always `rm -f out_0 err_0` first: HiRep appends. GPU builds (`WITH_GPU`) are not supported (the new files are excluded from GPU builds).

## 3. Input
One file drives both programs. Shared keys (identical meaning): `disc:mass` (= m_1), `disc:precision`, `disc:csw`, `disc:n_smr`, `disc:alpha`, `disc:configlist`, `HYP:weight0..2` (default 0; the smeared links are always built, as in the reference). Reference only: `disc:nhits`, `disc:source_type` (**must be 6**: other values of `compute_loops_smeared` free an unallocated field or do not smear). Split-even keys:
| key | meaning |
|---|---|
| `se:masses = m2;m3;...;mM` | heavier masses, strictly ascending, all > `disc:mass` (at least one) |
| `se:nhits = N` | assembled hits per configuration (compare `disc:nhits`) |
| `se:hits_per_level = n1;...;nM` | sub-hits; entries 1..M-1: gaps (m_k,m_{k+1}); entry M: heavy level. Default all 1 |
| `se:heavy_source_type = 0/6` | 0 volume noise (2 solves per gap sub-hit, 1 per heavy); 6 = reference code path (4T solves per sub-hit) |
| `se:print_levels = 1/0` | print `[SPLITEVEN] LEVEL` rows |
Invalid input stops with an error message. `disc:precision` = 1e-24 is a *squared* residual scale (`err2 = 0.5*precision`); the program checks the true residual `||D psi - eta||/||eta||` of every solve and aborts above `10*sqrt(precision)`. Worked example: `Disconnected/input_file_spliteven` (SU(2) 8x4^3, masses 0.1;0.3;0.6) and the commented SU(4) block in it.

## 4. Output
Per configuration: `[MAIN]` header lines (masses, N, n_l, smearing, precision), per-level `[SPLITEVEN] LEVEL level hit sub t ig Re Im` rows (level l<M: gap (m_l,m_{l+1}) already multiplied by (m_{l+1}-m_l); level M: heavy), `[SPLITEVEN] COST` lines (solves, wall time per level), then the block

    [CORR][0]Number of noise vector : nhits = N
    [CORR][0]<one descriptive line>
    [CORR][0]Output format  [t iGamma iSource Re Im]
    [CORR][0]t ig i Re Im           (i = hit, then t, then ig; format "%i %i %i %3.10e %3.10e")

**The `[CORR]` block has exactly the meaning, normalisation and format of `compute_loops_smeared` (`source_type 6`): treat it identically, with no summation over source timeslices, no extra factors, and no tau_src column.** (Pietro's old prototype output, which needed a sum over tau_src, is obsolete.) No other `[CORR]` lines are printed.

## 5. From loops to C_disc and C_full
For each channel (per configuration, then ensemble):

    C_disc(t) = (Nf^2 / V3^2) * eps_G * [ < (1/T) sum_t0 1/(N(N-1)) sum_{i!=j} L^(i)(t0+t) L^(j)(t0) >_cfg - < Lbar >_cfg^2 ]

`eps_G = -1` for ig 0..7, `+1` for 8..15; `Lbar` = mean over hits and t; time is periodic; jackknife over configurations with the VEV subtraction inside the jackknife; `Nf` default 2; `C_full = C_conn + C_disc` (SEMWall output already contains 1/V3^2). `Disconnected/spliteven_analysis/compare_disc.py` implements this.
Mistakes to avoid: averaging hits before pairing; keeping `i = j` terms (same noise: biased); mixing noise between hits; real-part-only products for ig 4, 9, 10, 11 (their loops are imaginary: use complex products, then take Re C and check Im C ~ 0); summing over a source time (there is none).

## 6. Comparison recipe (acceptance test)
```
cd Disconnected;  rm -f out_0 err_0
./compute_loops_smeared   -i input_file   && mv out_0 ref_out_0      # source_type 6, N = disc:nhits
rm -f out_0 err_0
./compute_loops_spliteven -i input_file   && mv out_0 se_out_0
python3 spliteven_analysis/compare_disc.py ref_out_0 se_out_0 --nf 2 --channels 0,4,8,9,10,11
```
(use a different `rlx_seed` for the two runs). Agreement: per-configuration loop z-scores `|z| <~ 4` with rms ~ 1 (both programs estimate the same number), `C_disc(t)` consistent within errors (z of the difference, chi^2 p-values are indicative; **use >= 30 configurations**: with 6 the jackknife is too crude, see CHECKPOINT_2). The script also prints the variance per hit and per level; the split-even gain is the variance ratio at equal *cost*, not at equal hits.
| symptom | probably |
|---|---|
| only ig 8 disagrees | VEV (the `<Lbar>^2` term), or a different mass / csw / smearing between runs |
| ratio exactly -1 in ig 4, 10 (and 9/11) in the loops | the reference was run with `source_type 0`, which has the opposite sign convention for antisymmetric Gt |
| loops agree, C_disc does not | the pairing (i != j, complex products, V3, Nf) in your own analysis |
| loops disagree in all channels with smearing | different `n_smr`, `alpha`, HYP weights or `csw` in the two inputs |
| split-even loops have far larger scatter than the reference | expected at 1 sub-hit per level: raise the heavy-level `n_M` (section 7); the reference's time dilution is very efficient for local-in-time loops |
| stray non-numeric `[CORR]` lines reported by the script | a HiRep routine printing `CORR` (heavy type 6: logger cache, report it) |

## 7. Choosing masses and hits
Rule of thumb from Giusti et al. (arXiv:1903.10447): FS1 = target + one heavier mass at `a m_q = m - m_c ~ 0.1`; FS2 = 5 masses `a m_q ~ {target, 0.02, 0.06, 0.15, 0.3}` with more sub-hits at the heavy end (`N_s = 1,1,2,3` for the gaps and 10 for the heavy level). `m_c` is the bare mass where the pion mass vanishes (or `kappa_c`, `m_c = 1/(2 kappa_c) - 4`) on your ensemble. Cost per assembled hit = `n_M * solves(heavy at m_M)` + `sum_k 2 n_k * solves(m_k, m_{k+1})`; heavier masses invert faster. 

### Measured: read this before spending production time (T8)
SU(2) clover, one 8x4^3 quenched cfg, m = 0.1;0.3;0.6, n_smr=1. **Gain** = var(ref)*time(ref) / (var*time) per hit of L(t), complex variance; >1 means split-even is cheaper than `compute_loops_smeared` for the same error from noise.
| variant | ig0 | ig4 | ig8 | ig9-11 |
|---|---|---|---|---|
| ladder 1;1;1, heavy type 0 | 0.004 | 0.07 | 28 | 0.02-0.03 |
| ladder 1;1;10, heavy type 0 (near optimal for type 0) | 0.01 | 0.18 | 73 | 0.07-0.08 |
| heavy type 6, optimal sub-hits (computed from level variances, not run) | 0.09 | 0.78 | 1.6 | 0.44-0.49 |
| plain volume noise at m_1 (no ladder) | 0.01 | 0.18 | 73 | 0.08 |

**On this setup split-even does not beat the reference except in ig 8**, and in ig 8 plain volume noise does as well. The gap levels are quiet (variance ~0.03-0.04 per sub-hit); the volume-noise heavy level (~2) dominates, and the reference's time+spin dilution is very efficient for ig 0,4,9-11.
Extrapolation to a time extent 8x longer (T=64), *assuming* per-t variances do not change and only the 4T cost of type 6 grows: type 0: ig0 0.08, ig4 1.4, ig8 580, ig9-11 0.6-0.7; type 6: ig0 0.5, ig4 2, ig8 1.7, ig9-11 1.4-1.6. Not measured; volume, mass and representation dependence unknown. Gauge noise, which neither method reduces, is not included.
Recommendation: before production, run both programs on a few of your configurations (`se:print_levels=1`) and compare variance*time per channel with `compare_disc.py` (last block). Optimal sub-hits: n_l proportional to sqrt(var_l / time_l). `t8_table.py` does this for the output of `check_spliteven_variance`. Possible improvements, not implemented: spin dilution of the noise in the kernels; a hopping-expansion treatment of the heavy level (as in the paper). Also, since each exact loop is real (ig 0,8) or imaginary (ig 4,9-11), an analysis may drop the other component of each hit before pairing (unbiased; reduces the split-even variance by about 2-5x in ig 4,9-11); this changes the analysis for both programs, so decide it once.

## 8. Limitations, UNVERIFIED
MPI execution (the new files compile with `-DWITH_MPI`; never run on more than one rank), GPU (unsupported), SU(4) 2AS statistics (only exactness on a 4x2^3 lattice, T5 and a driver smoke run; C-odd channels vanish there to 2e-15), LUMI performance, solver iteration counts (not available without editing existing files), heavy type 6 on production lattices (4T solves per sub-hit).
