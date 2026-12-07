#!/usr/bin/env python3
"""Table from the T8VAR/T8COST lines of check_spliteven_variance.  usage: t8_table.py out_0
gain = var_ref*cost_ref / (var*cost), cost = wall time per hit; >1 means cheaper than the reference.
For the ladder with optimal sub-hits n_l ~ sqrt(v_l/c_l) (continuous n_l): var*cost = (sum_l sqrt(v_l c_l))^2."""
import sys, math
V, C = {}, {}
for line in open(sys.argv[1]):
    p = line.split()
    if p and p[0].endswith('T8VAR'):
        V[(p[1], int(p[2]))] = list(map(float, p[3:7]))   # t_tot, t_sig, avg_tot, avg_sig
    elif p and p[0].endswith('T8COST'):
        C[p[1]] = (int(p[2]), float(p[3]), float(p[4]))   # N, solves, seconds
CH = [0, 4, 8, 9, 10, 11]
names = ['ref_type6_m1', 'std_volume_m1', 'gap_m1_m2', 'gap_m2_m3', 'heavy_type0_m3', 'heavy_type6_m3', 'ladder_1_1_1', 'ladder_1_1_10']
head = '%-24s' % 'estimator' + ''.join('%11s' % ('ig%d' % g) for g in CH)
for k, title in enumerate(['variance of L(t), complex', 'variance of L(t), signal component', 'variance of time average, complex',
                           'variance of time average, signal component']):
    print('\n== %s (per hit) ==\n%s   solves   time/ms' % (title, head))
    for n in names:
        print('%-24s' % n + ''.join('%11.2e' % V[(n, g)][k] for g in CH) + '%8.0f%10.1f' % (C[n][1], 1e3 * C[n][2]))
for k, title in enumerate(['L(t), complex', 'L(t), signal component', 'time average, complex', 'time average, signal component']):
    print('\n== gain over the reference at equal wall time: %s ==\n%s' % (title, head))
    ref = {g: V[('ref_type6_m1', g)][k] * C['ref_type6_m1'][2] for g in CH}
    for n in ['std_volume_m1', 'ladder_1_1_1', 'ladder_1_1_10']:
        print('%-24s' % n + ''.join('%11.3g' % (ref[g] / (V[(n, g)][k] * C[n][2])) for g in CH))
    for heavy in ['heavy_type0_m3', 'heavy_type6_m3']:
        lv = ['gap_m1_m2', 'gap_m2_m3', heavy]
        row, alloc = '', []
        for g in CH:
            vc = sum(math.sqrt(V[(l, g)][k] * C[l][2]) for l in lv) ** 2
            row += '%11.3g' % (ref[g] / vc)
            r = [math.sqrt(V[(l, g)][k] / C[l][2]) for l in lv]
            alloc.append('ig%d 1:%.1f:%.2g' % (g, r[1] / r[0], r[2] / r[0]))
        print('%-24s' % ('optimal, ' + heavy[:11]) + row)
        print('   optimal n1:n2:n3  ' + ' | '.join(alloc))
