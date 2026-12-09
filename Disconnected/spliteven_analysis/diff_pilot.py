#!/usr/bin/env python3
"""Summarise check_spliteven_variance output (T8VAR / T8MEAN / T8COST lines), e.g. from se:pilot = 1 runs.
usage: diff_pilot.py out_cfgA out_cfgB ...        (one output file per configuration; one is fine)
Gain = (variance x time of the baseline) / (variance x time of split-even), per hit, for the difference m1 - m2
(pair 12; pair 23 too if the file has it). >1 means split-even is cheaper. Baselines: 'std' = plain volume noise,
'dil' = time+spin dilution (reference path), both with the same noise at both masses.
With several files: geometric mean and [min, max]. Only needs the standard library."""
import sys, math
CH = [0, 4, 8, 9, 10, 11]
KIND = {0: 'L(t) complex', 1: 'L(t) signal', 2: 'time-avg complex', 3: 'time-avg signal'}

def load(fn):
    V, M, C = {}, {}, {}
    for line in open(fn):
        p = line.split()
        if not p: continue
        if p[0].endswith('T8VAR'): V[p[1], int(p[2])] = list(map(float, p[3:7]))
        elif p[0].endswith('T8MEAN'): M[p[1], int(p[2])] = (float(p[3]), float(p[4]))
        elif p[0].endswith('T8COST'): C[p[1]] = (int(p[2]), float(p[3]), float(p[4]))  # N, solves/hit, seconds/hit
        elif 'T8NOISE' in line: print(fn, line.strip())
    return V, M, C

gm = lambda a: math.exp(sum(map(math.log, a)) / len(a))
D = [load(f) for f in sys.argv[1:]]
if not D: sys.exit(__doc__)
pairs = [pr for pr in ('12', '23') if all(('diff_split_' + pr) in C for _, _, C in D)]
print('configurations: %d   hits: %s' % (len(D), {k: v[0] for k, v in D[0][2].items() if k.startswith('diff')}))
for pr in pairs:
    print('\ncost per hit, pair %s:' % pr, ', '.join('%s %d solves %.3g s' % (k, D[0][2][k][1], gm([C[k][2] for _, _, C in D]))
          for k in ('diff_split_' + pr, 'diff_std_' + pr, 'diff_dil_' + pr)))
    z = []
    for V, M, C in D:
        for g in CH:
            for a, b in (('split', 'std'), ('split', 'dil'), ('std', 'dil')):
                (x, ex), (y, ey) = M['diff_%s_%s' % (a, pr), g], M['diff_%s_%s' % (b, pr), g]
                z.append((x - y) / math.hypot(ex, ey))
    print('check, the three estimators have the same mean: %d comparisons, rms z = %.2f, max |z| = %.2f (expect ~1 and below ~3.5)'
          % (len(z), math.sqrt(sum(v * v for v in z) / len(z)), max(map(abs, z))))
    for k in (0, 1, 2, 3):
        print('\n== gain of split-even, difference %s, %s' % (pr, KIND[k]))
        for base in ('std', 'dil'):
            out = []
            for g in CH:
                r = [V['diff_%s_%s' % (base, pr), g][k] * C['diff_%s_%s' % (base, pr)][2] /
                     (V['diff_split_' + pr, g][k] * C['diff_split_' + pr][2]) for V, M, C in D]
                out.append('ig%d %.3g' % (g, gm(r)) + (' [%.3g,%.3g]' % (min(r), max(r)) if len(r) > 1 else ''))
            print('  vs %-3s  ' % base + '  '.join(out))
print('\nChannels: ig0 g5 | ig4 g0g5 | ig8 1 | ig9-11 g5 gi. "signal" = Re for ig0,8 and Im for ig4,9-11. Few hits give a crude variance (dilution especially).')
