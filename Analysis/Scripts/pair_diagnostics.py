"""Pair-level diagnostics for the source-averaged 2pt construction.

For each separation tau: reports the source pairs (t0, t1), the mean
gamma error of each pair's diagonal matrix elements, and where the
reference stopping rule (weighted running average, 1.5 sigma) actually
truncates the accumulation across the matrix elements.  Use it to judge
whether the boundary-most pairs carry useful signal or only noise.
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import glueballs2pt as G  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("-i", "--input", action="append", nargs="+", required=True)
    ap.add_argument("--Lt", type=int, required=True)
    ap.add_argument("--taumin", type=int, default=2)
    ap.add_argument("--taumax", type=int, default=46)
    ap.add_argument("--ops", default=None)
    ap.add_argument("--vev", choices=["auto", "none", "all"], default="auto")
    ap.add_argument("--pairs", choices=["srcavr", "middle"], default="srcavr")
    ap.add_argument("--dtau-max", type=int, default=60)
    ap.add_argument("--binsize", type=int, default=1)
    args = ap.parse_args()

    import pyobs

    fields, chan = G.load_input_groups(args.input)
    # block BEFORE the VEV subtraction (same order as the main tool)
    chan = G.block_onept(chan, args.binsize)
    if args.vev == "all" or (args.vev == "auto" and G.channel_is_vev(fields)):
        alldat = np.concatenate([dat for _, _, dat in chan.replicas], axis=0)
        mean = alldat.mean(axis=0)
        data = [dat - mean[None, :, :] for _, _, dat in chan.replicas]
    else:
        data = [dat for _, _, dat in chan.replicas]
    ops = [int(x) for x in args.ops.split(",")] if args.ops else list(range(chan.nops))

    pairlist = G.build_pairs(chan.tsl, args.Lt, args.taumin, args.taumax, args.pairs, args.dtau_max)

    print("%4s %5s  %-6s  %s" % ("tau", "npair", "pairs", "per-pair mean diagonal error (vs 1st pair)"))
    for tau, h in pairlist:
        id0 = np.array([np.where(chan.tsl == t0)[0][0] for _, t0, _ in h])
        id1 = np.array([np.where(chan.tsl == t1)[0][0] for _, _, t1 in h])
        o = pyobs.observable(description="diag tau=%d" % tau)
        for (rname, ic, _), dsub in zip(chan.replicas, data):
            d2 = G.twopt_per_config(dsub, id0, id1, ops)
            o.create(chan.ename, [d2.flatten()], icnfg=[list(ic)], rname=rname,
                     shape=(len(h), len(ops), len(ops)))
        [c, dc] = o.error()
        n = len(ops)
        diag_err = dc[:, range(n), range(n)].mean(axis=1)  # per pair
        # stopping rule: where does the accumulation truncate?
        aver = pyobs.cumsum(o / dc ** 2, axis=0) / np.cumsum(1 / dc ** 2, axis=0)
        [a, da] = aver.error()
        mask = np.fabs(a - c) - 1.5 * dc > 0
        stopk = np.full((n, n), len(h))
        for ia in range(n):
            for ib in range(n):
                idx = np.where(np.cumsum(mask[:, ia, ib]) == 1)[0]
                if len(idx) == 1 and len(np.unique(mask[:, ia, ib])) > 1:
                    stopk[ia, ib] = idx[0] + 1
        used = stopk.mean()
        pairs = " ".join("(%d,%d)" % (t0, t1) for _, t0, t1 in h)
        errs = " ".join("%.2f" % (e / diag_err[0]) for e in diag_err)
        print("%4d %5d  %-28s  %s" % (tau, len(h), pairs[:28], errs))
        print("      -> stopping rule uses %.1f/%d pairs on average (elements truncated early: %.0f%%)"
              % (used, len(h), 100 * np.mean(stopk < len(h))))


if __name__ == "__main__":
    main()
