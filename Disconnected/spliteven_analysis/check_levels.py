#!/usr/bin/env python3
"""T10: re-assemble [SPLITEVEN] LEVEL rows and compare with the [CORR] block of the same split-even log.
usage: check_levels.py SE_out_0   -> exit 1 if a stray [CORR] line or a relative deviation > 1e-9"""
import sys
import numpy as np
from compare_disc import parse_corr, parse_levels

names, L, stray = parse_corr(sys.argv[1])
levels, _ = parse_levels(sys.argv[1])
worst = 0.0
for corr, lv in zip(L, levels):
    N = corr.shape[0]
    tot = np.zeros_like(corr)
    for l, A in lv.items():          # rows sorted by (hit, sub)
        n = A.shape[0] // N
        tot += A.reshape(N, n, *A.shape[1:]).mean(axis=1)
    scale = max(np.abs(A).max() for A in lv.values())   # print precision is relative to the level values
    worst = max(worst, np.abs(tot - corr).max() / scale)
print('T10: %d configs, stray CORR lines %d, max |assembled - CORR| / max|level value| = %.2e, sub-hits per level %s'
      % (len(L), len(stray), worst, [lv_.shape[0] // L[0].shape[0] for lv_ in levels[0].values()]))
sys.exit(1 if stray or worst > 1e-9 or len(L) != len(levels) else 0)
