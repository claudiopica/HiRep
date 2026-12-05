#!/usr/bin/env python3
"""Parse and compare disconnected-loop output of compute_loops_smeared (reference)
and compute_loops_spliteven.  numpy only.   See README.md.

  python3 compare_disc.py REF_out_0 SE_out_0 [--nf 2] [--v3 N] [--channels 0,4,8,9,10,11] [--tmax T]
  python3 compare_disc.py --selftest

Loops: L[cfg] is an array (N, 16, T), complex, in HiRep's raw convention
(rows "t iGamma iSource Re Im" of the [CORR] block).
C_disc(t) = Nf^2/V3^2 * eps_G * [ <(1/T) sum_t0 1/(N(N-1)) sum_{i!=j} L_i(t0+t) L_j(t0)>_cfg - <Lbar>_cfg^2 ],
eps_G = -1 for ig=0..7, +1 for ig=8..15; jackknife over configurations.
"""
import sys, re, math, argparse
import numpy as np

NG = 16
ROW = re.compile(r'^\[CORR\]\[\d+\](\d+) (\d+) (\d+) (\S+) (\S+)\s*$')
KNOWN_TEXT = ('Number of noise vector', 'Output format', 'Time and spin dilution', 'Split-even frequency-splitting',
              'Pure volume source', 'Start to perform', 'Contraction done')


def parse_corr(path):
    """[CORR] rows of either program -> (names, [L (N,16,T) complex], stray_lines)."""
    names, rows, stray = [], [], []
    cur = None
    for line in open(path):
        if 'Configuration from' in line and line.startswith('[MAIN]'):
            names.append(line.split('Configuration from')[1].strip())
            cur = []
            rows.append(cur)
            continue
        if not line.startswith('[CORR]'):
            continue
        m = ROW.match(line)
        if m:
            if cur is None:
                raise ValueError('CORR row before any "Configuration from" line')
            cur.append((int(m.group(1)), int(m.group(2)), int(m.group(3)), float(m.group(4)), float(m.group(5))))
        elif not any(k in line for k in KNOWN_TEXT):
            stray.append(line.rstrip())
    out = []
    for r in rows:
        a = np.array(r, dtype=float)
        N, T = int(a[:, 2].max()) + 1, int(a[:, 0].max()) + 1
        assert len(a) == N * T * NG, 'incomplete [CORR] block: %d rows, expected %d' % (len(a), N * T * NG)
        L = np.zeros((N, NG, T), dtype=complex)
        L[a[:, 2].astype(int), a[:, 1].astype(int), a[:, 0].astype(int)] = a[:, 3] + 1j * a[:, 4]
        out.append(L)
    return names, out, stray


def parse_levels(path):
    """[SPLITEVEN] LEVEL rows -> per cfg dict level -> array (nrows_hit_sub, 16, T); plus COST lines."""
    cfgs, cur, cost = [], None, []
    for line in open(path):
        if line.startswith('[MAIN]') and 'Configuration from' in line:
            cur = {}
            cfgs.append(cur)
            cost.append([])
        elif line.startswith('[SPLITEVEN]'):
            p = line.split(']', 2)[2].split()
            if p and p[0] == 'LEVEL' and len(p) == 8 and p[1].isdigit():
                lv, hit, sub, t, ig = map(int, p[1:6])
                cur.setdefault(lv, {})[(hit, sub, t, ig)] = float(p[6]) + 1j * float(p[7])
            elif p and p[0] == 'COST':
                cost[-1].append(dict(level=int(p[2]), solves=int(p[p.index('solves') + 1]), time=float(p[p.index('time') + 1])))
    res = []
    for c in cfgs:
        d = {}
        for lv, dd in c.items():
            keys = sorted({(h, s) for (h, s, t, g) in dd})
            T = max(t for (h, s, t, g) in dd) + 1
            A = np.zeros((len(keys), NG, T), dtype=complex)
            idx = {k: i for i, k in enumerate(keys)}
            for (h, s, t, g), v in dd.items():
                A[idx[(h, s)], g, t] = v
            d[lv] = A
        res.append(d)
    return res, cost


def lattice_from_log(path):
    for line in open(path):
        m = re.search(r'Global size is (\d+)x(\d+)x(\d+)x(\d+)', line)
        if m:
            T, X, Y, Z = map(int, m.groups())
            return T, X * Y * Z
    return None, None


def eps(ig):
    return -1.0 if ig < 8 else 1.0


def per_cfg_pairs(L):
    """P(t) (16,T) = (1/T) sum_t0 1/(N(N-1)) sum_{i!=j} L_i(t0+t) L_j(t0); and Lbar (16,)."""
    N, _, T = L.shape
    S = L.sum(0)
    P = np.zeros((NG, T), dtype=complex)
    for t in range(T):
        sh = np.roll(L, -t, axis=2)           # L_i(t0+t)
        full = (np.roll(S, -t, axis=1) * S).mean(axis=1)
        diag = (sh * L).sum(0).mean(axis=1)
        P[:, t] = (full - diag) / (N * (N - 1))
    return P, L.mean(axis=(0, 2))


def cdisc_jack(Ls, nf, v3):
    """-> C (16,T) complex, err (16,T) (jackknife, on real and imaginary parts separately: err_re, err_im), C_jk (ncfg,16,T)."""
    Pb = [per_cfg_pairs(L) for L in Ls]
    P = np.array([p for p, _ in Pb])
    B = np.array([b for _, b in Pb])
    n = len(Ls)
    pref = nf ** 2 / v3 ** 2
    e = np.array([eps(i) for i in range(NG)])[:, None]

    def C(idx):
        return pref * e * (P[idx].mean(0) - B[idx].mean(0)[:, None] ** 2)
    full = C(np.arange(n))
    jk = np.array([C(np.delete(np.arange(n), k)) for k in range(n)])
    var = (n - 1) / n * ((jk.real - jk.real.mean(0)) ** 2).sum(0)
    var_i = (n - 1) / n * ((jk.imag - jk.imag.mean(0)) ** 2).sum(0)
    return full, np.sqrt(var), np.sqrt(var_i), jk


def chi2_sf(x, k):
    """upper tail of chi^2 with k dof (regularised upper incomplete gamma)."""
    a, z = k / 2.0, x / 2.0
    if z <= 0:
        return 1.0
    if z < a + 1:
        s, term, n = 1.0 / a, 1.0 / a, 0
        while abs(term) > 1e-15 * abs(s) and n < 10000:
            n += 1
            term *= z / (a + n)
            s += term
        return 1.0 - s * math.exp(-z + a * math.log(z) - math.lgamma(a))
    b, c, d = z + 1 - a, 1e300, 1.0 / (z + 1 - a)
    h = d
    for i in range(1, 10000):
        an = -i * (i - a)
        b += 2
        d = an * d + b
        d = 1e-300 if abs(d) < 1e-300 else d
        c = b + an / c
        c = 1e-300 if abs(c) < 1e-300 else c
        d = 1 / d
        dl = d * c
        h *= dl
        if abs(dl - 1) < 1e-15:
            break
    return math.exp(-z + a * math.log(z) - math.lgamma(a)) * h


def loop_agreement(Lr, Ls, chans):
    """per-configuration loops: z = (mean_se - mean_ref)/sqrt(se^2+se^2) per (ig,t), real and imaginary parts."""
    out = []
    for a, b in zip(Lr, Ls):
        ma, mb = a.mean(0), b.mean(0)
        sa = lambda x: x.std(0, ddof=1) / math.sqrt(len(x))
        den_r = np.sqrt(sa(a.real) ** 2 + sa(b.real) ** 2) + 1e-300
        den_i = np.sqrt(sa(a.imag) ** 2 + sa(b.imag) ** 2) + 1e-300
        z = np.concatenate([((mb - ma).real / den_r)[chans].ravel(), ((mb - ma).imag / den_i)[chans].ravel()])
        out.append(z)
    return out


def report(args, ref, se, names_r, names_s, T, v3):
    chans = [int(c) for c in args.channels.split(',')]
    nf = args.nf
    print('configs: ref %d, se %d;  T=%d V3=%d Nf=%g;  hits/cfg: ref %s, se %s' % (len(ref), len(se), T, v3, nf, ref[0].shape[0], se[0].shape[0]))
    print('\n== per-configuration loops: max|z| over t and Re/Im, channels %s ==' % chans)
    zs = loop_agreement(ref, se, chans)
    for k, z in enumerate(zs):
        print('  cfg %d  max|z| = %.2f   rms z = %.2f' % (k, np.abs(z).max(), np.sqrt((z ** 2).mean())))
    for name, L in (('ref', ref), ('se', se)):
        m = np.mean([l.mean(axis=(0, 2)) for l in L], axis=0)
        print('  <Lbar> %s: ' % name + '  '.join('ig%d=%.4g%+.2gi' % (c, m[c].real, m[c].imag) for c in chans))
    Cr, er, eri, jr = cdisc_jack(ref, nf, v3)
    Cs, es, esi, js = cdisc_jack(se, nf, v3)
    paired = names_r == names_s and len(ref) == len(se)
    if paired:
        d = js - jr
        n = len(ref)
        ed = np.sqrt((n - 1) / n * ((d.real - d.real.mean(0)) ** 2).sum(0))
        print('\n== C_disc(t): configurations shared -> jackknife of the difference ==')
    else:
        ed = np.sqrt(er ** 2 + es ** 2)
        print('\n== C_disc(t): independent ensembles ==')
    tmax = args.tmax if args.tmax else T // 2
    for c in chans:
        print(' ig=%d (eps=%+d)   t:  C_ref  +-err | C_se +-err | z   (Im parts: max|Im|/err ref %.1f se %.1f)' %
              (c, eps(c), np.abs(Cr[c].imag / (eri[c] + 1e-300)).max(), np.abs(Cs[c].imag / (esi[c] + 1e-300)).max()))
        zz = []
        for t in range(tmax + 1):
            z = (Cs[c, t].real - Cr[c, t].real) / (ed[c, t] + 1e-300)
            zz.append(z)
            print('   %2d  %+.4e +- %.1e | %+.4e +- %.1e | %+5.2f' % (t, Cr[c, t].real, er[c, t], Cs[c, t].real, es[c, t], z))
        chi2 = float(np.sum(np.square(zz)))
        print('   chi2/ndf = %.2f/%d  p = %.3g   (points are correlated: indicative)' % (chi2, len(zz), chi2_sf(chi2, len(zz))))
    return zs


def diagnostics(ref, se, levels, cost, chans):
    print('\n== variance per hit (mean over t of var Re L, per ig; hits and configurations pooled) ==')
    for name, L in (('ref', ref), ('se', se)):
        v = np.mean([l.real.var(axis=0, ddof=1) for l in L], axis=0).mean(axis=1)
        print('  %s: ' % name + '  '.join('ig%d=%.3e' % (c, v[c]) for c in chans))
    if levels and any(levels):
        print('  per level (variance over sub-hits, Re), and cost per sub-hit (solves, wall s) from COST lines:')
        for lv in sorted(levels[0]):
            v = np.mean([l[lv].real.var(axis=0, ddof=1) for l in levels if lv in l], axis=0).mean(axis=1)
            cs = [c for cc in cost for c in cc if c['level'] == lv]
            ns = np.mean([c['solves'] for c in cs]) / max(1, levels[0][lv].shape[0]) if cs else float('nan')
            tm = np.mean([c['time'] for c in cs]) / max(1, levels[0][lv].shape[0]) if cs else float('nan')
            print('   level %d: ' % lv + '  '.join('ig%d=%.3e' % (c, v[c]) for c in chans) + '   solves/sub-hit %.1f time/sub-hit %.3g s' % (ns, tm))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('ref', nargs='?')
    ap.add_argument('se', nargs='?')
    ap.add_argument('--nf', type=float, default=2.0)
    ap.add_argument('--v3', type=int, default=None)
    ap.add_argument('--channels', default='0,4,8,9,10,11')
    ap.add_argument('--tmax', type=int, default=None)
    ap.add_argument('--selftest', action='store_true')
    args = ap.parse_args(argv)
    if args.selftest:
        return selftest()
    nr, ref, sr = parse_corr(args.ref)
    ns, se, ss = parse_corr(args.se)
    for nm, st in (('ref', sr), ('se', ss)):
        if st:
            print('WARNING: %d stray non-numeric [CORR] lines in %s output, e.g. %r' % (len(st), nm, st[0]))
    T, v3 = lattice_from_log(args.se)
    if T is None:
        T = ref[0].shape[2]
    v3 = args.v3 or v3
    if v3 is None:
        sys.exit('cannot determine V3: pass --v3')
    report(args, ref, se, nr, ns, T, v3)
    levels, cost = parse_levels(args.se)
    diagnostics(ref, se, levels, cost, [int(c) for c in args.channels.split(',')])


def write_fake(path, names, Ls):
    with open(path, 'w') as f:
        f.write('[GEOMETRY_INIT][0]Global size is %dx2x2x2\n' % Ls[0].shape[2])
        for nm, L in zip(names, Ls):
            f.write('[MAIN][0]Configuration from %s\n[CORR][0]Number of noise vector : nhits = %d \n' % (nm, L.shape[0]))
            f.write('[CORR][0]Output format  [t iGamma iSource Re Im] \n')
            for i in range(L.shape[0]):
                for t in range(L.shape[2]):
                    for g in range(NG):
                        f.write('[CORR][0]%d %d %d %3.10e %3.10e \n' % (t, g, i, L[i, g, t].real, L[i, g, t].imag))


def selftest():
    """L_i^c(t) = mu_g + g_c(t) + n_i(t) with white g (var sg2), n (var sn2): C(t) = pref*eps*sg2*delta_{t,0} for ig, 0 elsewhere."""
    rng = np.random.default_rng(7)
    T, ncfg, N, sg2, sn2, mu = 6, 400, 8, 0.5, 2.0, 1.5
    v3, nf = 8, 2.0

    def gen():
        Ls = []
        for _ in range(ncfg):
            g = rng.normal(0, math.sqrt(sg2), (1, NG, T)) + 1j * rng.normal(0, math.sqrt(sg2), (1, NG, T))
            n = rng.normal(0, math.sqrt(sn2), (N, NG, T)) + 1j * rng.normal(0, math.sqrt(sn2), (N, NG, T))
            Ls.append(mu * (1 + 1j) + g + n)
        return Ls
    A, B = gen(), gen()
    import tempfile, os
    d = tempfile.mkdtemp()
    names = ['cfg%d' % k for k in range(ncfg)]
    write_fake(d + '/a', names, A)
    write_fake(d + '/b', names, B)
    nr, ra, st = parse_corr(d + '/a')
    nb, rb, st2 = parse_corr(d + '/b')
    assert not st and not st2 and nr == names
    assert np.allclose(ra[3], A[3], rtol=1e-9, atol=1e-9)
    C, e, ei, _ = cdisc_jack(ra, nf, v3)
    # complex product: E[(mu(1+i)+g)(mu(1+i)+g')] -> subtracted; g complex white: E[g(t)g(t)] = sg2*(1-1)=0 for the plain product
    # so use the true value: Re E[g g] = sg2 - sg2 = 0 -> C = 0 for all t; check against zero with errors
    z = C.real / e
    print('selftest: max |C/err| over ig,t (expect O(1), true C = 0): %.2f' % np.abs(z).max())
    ok = np.abs(z).max() < 5
    # known nonzero case: real noise
    rng2 = np.random.default_rng(11)
    Ls = []
    for _ in range(ncfg):
        g = rng2.normal(0, math.sqrt(sg2), (1, NG, T))
        Ls.append(mu + g + rng2.normal(0, math.sqrt(sn2), (N, NG, T)) + 0j)
    C, e, ei, _ = cdisc_jack(Ls, nf, v3)
    pref = nf ** 2 / v3 ** 2
    ex = np.zeros(T)
    ex[0] = sg2 * pref
    for ig in (0, 8):
        zz = (C[ig].real - eps(ig) * ex) / e[ig]
        print('selftest ig=%d: C(t=0)=%.4f (exact %.4f), max |z| over t = %.2f' % (ig, C[ig, 0].real, eps(ig) * ex[0], np.abs(zz).max()))
        ok = ok and np.abs(zz).max() < 5
    # identical programs compared with each other must be consistent
    zs = loop_agreement(ra[:3], rb[:3], [0, 8])
    print('selftest loop agreement max|z| = %.2f' % max(np.abs(x).max() for x in zs))
    ok = ok and max(np.abs(x).max() for x in zs) < 5
    # chi2 tail sanity
    assert abs(chi2_sf(3.84, 1) - 0.05) < 1e-3 and abs(chi2_sf(18.307, 10) - 0.05) < 1e-3
    print('SELFTEST', 'PASS' if ok else 'FAIL')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
