# DEV_NOTES

## Mac build recipe (T0, verified 2026-12-05)
Clang 21 (`cc`); the autosun C++ generator needs the wrapper of D2:
```
SH=<scratch>/shim            # contains prelude.h and an executable `g++` (sh script, see below)
export PATH=$SH:$PATH
perl Make/write_mkflags.pl -f Make/MkFlags.ini -n 2 -r FUND -t A --no-mpi --clover --cc cc   # Wilson: drop --clover; SU(4): -n 4 -r 2A
rm -rf build && cd TestProgram/Disconnected && ../../Make/nj check_disc_2
rm -f out_0 err_0 && ./check_disc_2 -i check_disc_2.in ; echo $?       # -> 0, ~7 s
```
`g++` wrapper: `exec /usr/bin/clang++ -isystem /Library/Developer/CommandLineTools/SDKs/MacOSX.sdk/usr/include/c++/v1 -include $SH/prelude.h "$@"`
`prelude.h`: `#include <cmath> <cstdlib> <cstring> <fstream> <iomanip> <iostream> <sstream> <complex>` then `#define complex autosun_complex`.
Full rebuild: SU(2) 16 s wall, SU(4) 2AS 32 s wall.
The wrapper is committed as `scripts/mac_shim/` (`export PATH=$PWD/scripts/mac_shim:$PATH`, or `SE_MAC_SHIM=1` for the test script). Python needs numpy: here `/Users/pietro/opt/miniforge3/bin/python3`.

## Code map
- `LibHR/Observables/spliteven.c`: `se_gammas_init` (Gt from spin macros), `se_contract_sink`, `se_gap_hit`, `se_heavy_hit`, `se_heavy6` (wraps `measure_loops_smeared`, CORR silenced), `se_ladder`, `se_print_corr`, `se_prod_solve` (residual assertion).
- Tests (`TestProgram/Disconnected/`): `_exact` (T3,T4; SU(4) via `_su4tiny.in`), `_production` (T5), `_convention` (T2), `_stat` (T7), `_free` (T6), `_variance` (T8, report only). T9/T10: drivers + `spliteven_analysis/{compare_disc,check_levels}.py`.
- All: `SE_MAC_SHIM=1 scripts/spliteven_tests.sh su2-wilson|su2-clover|su4-2as-clover`.

## T12 MPI review checklist
- [x] contraction loops over local sites, global t from `zerocoord[0]`, `global_sum` of the per-t array (spliteven.c `se_contract_sink`)
- [x] halo exchange: `gaussian_smearing` and `Dphi`/`Cphi`/`calc_propagator` exchange their own inputs; `HYP_f` is built by the same calls as the reference
- [x] noise from HiRep's per-rank generator (`z2_spinor_field`); no assumption on NP_*
- [x] norms/residual use global `sqnorm`, so all ranks abort together; printing through `lprintf`
- [x] unit-vector test sources are written only by the owning rank
- [x] `mpicc -DWITH_MPI -c` of `spliteven.c` and `compute_loops_spliteven.c`: no warnings (objects only; never linked or run)
- Note: the contraction is not OpenMP-threaded (cheap compared with the solves).

## T8 full tables
`docs/spliteven/logs/t8_table.txt` (variances, cost, gains, optimal sub-hits); raw `t8_su2clover_out.txt`. Cross-check: measured ladder variance equals the sum over levels of var_l/n_l (1;1;1: 1.80 vs 1.80; 1;1;10: 0.236 vs 0.240, ig0).
