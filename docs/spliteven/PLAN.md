# PLAN (split-even ladder)

## Files
| file | role |
|---|---|
| `Include/Observables/spliteven.h`, `LibHR/Observables/spliteven.c` | library, prefix `se_`; header `NOCOMPILE= WITH_GPU`, SF/theta BC exclusions as `loop_tools.c:7-8` |
| `Disconnected/compute_loops_spliteven.c` | driver (old prototype -> `Disconnected/legacy/compute_loops_spliteven_prototype.c`) |
| `TestProgram/Disconnected/check_spliteven_{exact,production,...}.c/.in` | tests |
| `Disconnected/spliteven_analysis/compare_disc.py` | analysis |

## Library API (all `se_*`)
```c
typedef void (*se_solve_f)(spinor_field *out, spinor_field *in, double m, void *ctx); /* out = D_m^{-1} in, 1 field */
typedef void (*se_source_f)(spinor_field *eta, int level, int hit, int sub, void *ctx); /* fills 1 field */
typedef struct { int n_smr; double alpha; suNf_field *HYP_f;            /* S = G^(2 n_smr), G on HYP_f */
                 se_solve_f solve; void *solve_ctx; se_source_f source; void *source_ctx;
                 spinor_field *w; /* workspace, <= 8 fields */ } se_ctx;
extern void represent_smeared_field(suNg_field*, suNf_field*);   /* P9 */
void se_gammas_init(void);                         /* Gt[16][4][4] from macros, incl. c_ig */
void se_smear(se_ctx*, spinor_field *f);           /* f <- S f, uses workspace */
void se_contract_sink(spinor_field *l, spinor_field *r, hr_complex *out /*[16*GLB_T]*/); /* sum_x <l, Gt^T r>, global_sum */
void se_gap_hit(se_ctx*, spinor_field *eta, double mr, double ms, hr_complex *out);   /* 2 solves; (ms-mr) applied */
void se_heavy_hit(se_ctx*, spinor_field *eta, double m, hr_complex *out);             /* option 0: <S eta, Gt^T D^-1 S eta>, 1 solve */
void se_heavy6(double m,int n,... , hr_complex *out);   /* option 6: wraps measure_loops_smeared(type 6, STORE); CORR silenced (P10) */
typedef struct { int M; double *m; int N; int *n_l; int heavy_type; int print_levels; } se_ladder_par;
void se_ladder(se_ctx*, se_ladder_par*, hr_complex *L /*[N][16*GLB_T]*/);  /* per-level rows + COST lines; telescoping */
void se_print_corr(hr_complex *L, int N);          /* header + CORR rows, reference format */
/* production solver */
void *se_prod_solver_new(double acc); se_solve_f se_prod_solve; void se_prod_solver_free(void*);
```
Data flow per sub-hit: `source` -> eta; gap: `g5 eta`, solve at m_r, `g5` -> left; solve at m_s -> right; smear both; contract; scale by (m_s-m_r). Heavy: smear eta -> s; solve -> p; contract(s,p). Level mean over its n_l sub-hits; assembled L^(i) = heavy + sum gaps (fresh noise per sub-hit).

Production solver: caches the current mass; on a mass change `free_propagator_eo()` then `init_propagator_eo(1,&m,acc)` (P4); zeros the output (P5); `calc_propagator(out,in,1)`; true residual with `Dphi`/`Cphi`; counts solves/time; aborts per D5.

MPI: loops over local sites, global t = `zerocoord[0]+t`, `global_sum` per-t arrays, rank-0 printing via `lprintf`.

## Driver
Reads `disc:*`, `HYP:*`, `se:*` (spec 5.3); validates; per config: read, `represent_gauge_field`, HYP_f (`HYP_smearing` + `represent_smeared_field`, always); `se_ladder`; `se_print_corr`.
