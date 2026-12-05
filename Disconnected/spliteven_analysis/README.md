# compare_disc.py

Parses `[CORR]` blocks of `compute_loops_smeared` (reference, `disc:source_type = 6`) and `compute_loops_spliteven` with **one** function (`parse_corr`), so a format mismatch shows up immediately; it warns about stray non-numeric `[CORR]` lines.

```
python3 compare_disc.py REF/out_0 SE/out_0 [--nf 2] [--v3 N] [--channels 0,4,8,9,10,11] [--tmax 4]
python3 compare_disc.py --selftest
```
Needs Python 3 + numpy (no scipy). `V3` and `T` are read from the `Global size is TxXxYxZ` line of the split-even log unless `--v3` is given.

Output: per-configuration loop z-scores (split-even minus reference, real and imaginary parts separately, standard errors over hits); mean loops; `C_disc(t)` of both programs with jackknife errors (formula in the file header; `eps = -1` for ig 0..7, +1 for ig 8..15, complex products, pairs i != j); per-t z-score of the difference and a chi2/p-value (indicative: neighbouring t are correlated, and with few configurations the jackknife errors are Student-t distributed, so p-values are optimistic-pessimistic by a factor you should not over-read; use >= 20 configurations). If both logs list the same configurations the error is the jackknife of the difference (shared gauge noise cancels); otherwise the two errors are added in quadrature. Last block: variance per hit per channel for both programs and per split-even level (from `[SPLITEVEN] LEVEL`/`COST` rows), with solves and wall time per sub-hit.

`parse_levels` reads `[SPLITEVEN] LEVEL level hit sub t ig Re Im` rows.
