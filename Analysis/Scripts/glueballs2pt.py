#!/usr/bin/env python3
"""glueballs2pt.py - construct 2pt glueball correlators from 1pt observables.

Reference implementation: the pyobs-programmer pipeline acquired in
acquisitions/2026-12-14-pyobs-2pt-scripts/ (create_observables.py,
source_average.py, merge_gb_tor.py; see that directory's MANIFEST.md
for the full reconstructed contract).  This tool reproduces that
construction from the 1pt files produced by glueballsfilter.py -P
{pyobs,pyerrors}, with these generalizations:

  * input in either library format (.pyobs / .json.gz), auto-detected;
    each -i occurrence is one measurement stream (its files, e.g. the
    chunked logs of one run, are pooled and ordered by configuration
    id); repeated -i occurrences are independent runs (replicas), which
    may share configuration numbering;
  * gb + tor merge (--tor) into a joint 'gbtor' operator set;
  * channel naming: outputs follow the reference convention
    2pt_<tag>_<channel>_blocked{binsize}[_srcavr][<suffix>], tag in
    {gb, tor, gbtor};
  * the time-pair sets are derived from the measured time grid
    carried in the 1pt files (the reference hardcodes the exclusion
    of the unmeasured multilevel slices; here the grid itself rules);
  * the vacuum-subtraction policy is explicit (--vev auto|none|all;
    auto subtracts the per-time complex sample mean for
    P=(0,0,0) A1plusOhP channels, matching the reference usage);
  * output in pyobs and/or pyerrors format (the 2pt is real by
    construction; pyerrors exports a single real array and carries
    the metadata as a JSON payload in the file description).

The source-average rule and all estimator conventions follow the
reference exactly (see MANIFEST.md): blocking happens on the 1pt
BEFORE the 2pt construction; the per-pair 2pt observables carry one
delta per configuration; the source average is the reference
weighted running average with the 1.5-sigma stopping rule
(--average-mode cumsum) or a plain equal-weight mean (plain).

Requires numpy and (for the respective backends) pyobs and/or
pyerrors.  No HiRep installation is needed.
"""

import argparse
import gzip
import json
import os
import re
import sys

import numpy as np

# ---------------------------------------------------------------------------
# loading


class OneptChannel:
    """A 1pt channel loaded from -P files, in a library-agnostic form.

    replicas: list of (rname, icnfg ndarray, data ndarray
    [ncfg, ntimes, nops] complex)
    """

    def __init__(self, stem, ename, tsl, replicas, description):
        self.stem = stem
        self.ename = ename
        self.tsl = np.asarray(tsl)
        self.replicas = replicas
        self.description = description
        self.nops = replicas[0][2].shape[2] if replicas else 0
        self.ntimes = len(self.tsl)


def parse_stem(fname):
    """Channel fields from a 1pt file name: 1pt[_tag]_P=(..)_Irrep=..
    _Charge=.._Irrep_ev=..  (accepts our 1pt_/1ptTor_ and the
    reference 1pt_gb_/1pt_tor_/1pt_gbtor_ conventions).  Chunked
    inputs may carry an explicit trailing chunk tag
    (<stem>.chunkA.pyobs) or live in per-chunk directories with the
    canonical file name (the reference convention)."""
    base = os.path.basename(fname)
    for ext in (".pyobs", ".json.gz"):
        if base.endswith(ext):
            base = base[: -len(ext)]
            break
    base = re.sub(r"\.(chunk|part)[A-Za-z0-9_]*$", "", base)
    m = re.match(r"^1pt(?:Tor|_gb|_tor|_gbtor)?_(P=\(.+\)_Irrep=\S+_Charge=[+-]_Irrep_ev=\S+)$", base)
    if m is None:
        raise ValueError("cannot parse channel from file name: " + fname)
    return m.group(1)


def channel_is_vev(fields):
    """The reference subtracts the mean for the 000 A1plusOhP channels."""
    return "(0,0,0)" in fields and "A1plusOhP" in fields


_TABLE_RE = re.compile(r"\|(\d+)=([^|]*)")
_IDS_RE = re.compile(r"(?:Op id|Tor id)=((?:\s+\d+)+)")
_BLOCK_RE = re.compile(r"Blocking iteration on the observables=(\d+)")


def parse_operator_meta(descriptions, required=True):
    """Operator identification from 1pt archive descriptions.

    glueballsfilter -P archives carry the measurement-log
    identification block in the onept description: the construction
    table ``|85=xy-x-y|86=...|`` (a construction may be the empty
    string), the base id list (``Op id= 85 86 ... (repeated nblocking
    times)`` / ``Tor id= 0 1 2 3``) and the blocking iteration count
    (``Blocking iteration on the observables=3``).  All non-empty
    descriptions must agree.  Returns {'table': {id: construction},
    'base_ids': [..], 'blocking': int} or None when no identification
    is present (and ``required`` is False)."""
    metas = set()
    for desc in descriptions:
        if not desc:
            continue
        table = dict((int(i), s) for i, s in _TABLE_RE.findall(desc))
        m = _IDS_RE.search(desc)
        if m is None or not table:
            continue
        ids = tuple(int(x) for x in m.group(1).split())
        b = _BLOCK_RE.search(desc)
        blocking = int(b.group(1)) if b else 1
        metas.add((tuple(sorted(table.items())), ids, blocking))
    if not metas:
        if required:
            raise ValueError("no operator identification found in the 1pt descriptions")
        return None
    if len(metas) > 1:
        raise ValueError("inconsistent operator identification across 1pt files")
    items, ids, blocking = next(iter(metas))
    return {"table": dict(items), "base_ids": list(ids), "blocking": blocking}


def operator_meta_lists(opmeta, tor=False):
    """Per-index (labels, ids, blocking levels) from a parsed operator
    meta.  Index order is blockwise: index i maps to base id
    ``base_ids[i % nbase]`` at blocking level ``i // nbase + 1``
    (established empirically from the per-operator signal profile).

    Labels: glueballs ``<construction>B<level>``; tor ``T`` for the
    empty construction, ``T-<construction>`` otherwise (the tor
    operators are not blocked)."""
    table, ids, blocking = opmeta["table"], opmeta["base_ids"], opmeta["blocking"]
    labels, opids, levels = [], [], []
    for i in range(len(ids) * blocking):
        base = ids[i % len(ids)]
        c = table[base]
        lvl = i // len(ids) + 1
        if tor:
            lab = "T" + c if c else "T"
            if blocking > 1:
                lab += "B%d" % lvl
        else:
            lab = "%sB%d" % (c if c else "op%d" % base, lvl)
        labels.append(lab)
        opids.append(base)
        levels.append(lvl)
    return labels, opids, levels


def _context_quiet():
    """Silence C-level stdout (the BDIO/Bison library prints its own
    progress lines; pyobs has no switch for them).  C stdio buffers
    must be flushed inside the window, or the messages reappear after
    the fd is restored."""
    import contextlib
    import ctypes
    import os

    @contextlib.contextmanager
    def _quiet():
        sys.stdout.flush()
        ctypes.CDLL(None).fflush(None)
        devnull = os.open(os.devnull, os.O_WRONLY)
        saved = os.dup(1)
        os.dup2(devnull, 1)
        try:
            yield
        finally:
            sys.stdout.flush()
            ctypes.CDLL(None).fflush(None)
            os.dup2(saved, 1)
            os.close(devnull)
            os.close(saved)

    return _quiet()
def load_onept(fname):
    """Load one 1pt channel file (.pyobs or .json.gz)."""
    if fname.endswith(".pyobs"):
        with _context_quiet():
            return _load_pyobs(fname)
    if fname.endswith(".json.gz"):
        return _load_pyerrors(fname)
    raise ValueError("unsupported file type: " + fname)


def _load_pyobs(fname):
    import pyobs

    res = pyobs.IO.load(fname)
    if not isinstance(res, dict) or "onept" not in res or "tsl" not in res:
        raise ValueError(
            fname + ": old -P format (bare observable); regenerate with the "
            "updated glueballsfilter.py (the archive must carry onept/tsl/Nops)"
        )
    o = res["onept"]
    tsl = np.asarray(res["tsl"])
    nops = int(res["Nops"])
    mean = np.asarray(o.mean)
    if mean.shape != (len(tsl), nops):
        raise ValueError(fname + ": inconsistent onept shape/tsl/Nops")
    replicas = []
    for key, d in o.delta.items():
        ename, rname = key.split(":")
        # pyobs deltas are deviations from the ensemble mean
        ncfg = d.delta.shape[1]
        raw = mean[None, :, :] + d.delta.T.reshape(ncfg, len(tsl), nops)
        icnfg = np.asarray(d.idx)
        replicas.append((rname, icnfg, raw))
    if not replicas:
        raise ValueError(fname + ": no replica data found")
    return OneptChannel(parse_stem(fname), ename, tsl, replicas, o.description)


def _load_pyerrors(fname):
    import pyerrors.input.json as peinput

    r = peinput.load_json(fname, verbose=False)
    if len(r) != 2:
        raise ValueError(fname + ": expected [re, im] arrays")
    re_, im_ = r[0], r[1]
    # metadata from the file-level description (META payload)
    with gzip.open(fname, "rt") as f:
        top = json.load(f)
    desc = top.get("description", "")
    meta = {}
    mm = re.search(r"\| META (\{.*\})\s*$", desc)
    if mm:
        meta = json.loads(mm.group(1))
    tsl = np.asarray(meta["tsl"])
    nops = int(meta["Nops"])
    ntimes = re_.shape[0]
    if re_.shape != (ntimes, nops):
        raise ValueError(fname + ": array shape inconsistent with META")
    # rebuild per-config values: r_values + deltas per element
    # (single ensemble, possibly multi-range idl from several chunks)
    o0 = re_[0][0]
    ename = list(o0.idl.keys())[0]
    idl = list(o0.idl[ename])
    icnfg = np.asarray(idl)
    ncfg = len(icnfg)
    raw = np.zeros((ncfg, ntimes, nops), dtype=complex)
    for t in range(ntimes):
        for op in range(nops):
            orr = re_[t][op]
            oim = im_[t][op]
            raw[:, t, op] = orr.r_values[ename] + orr.deltas[ename] + 1j * (
                oim.r_values[ename] + oim.deltas[ename]
            )
    return OneptChannel(parse_stem(fname), ename, tsl, [("r0", icnfg, raw)], desc)


# ---------------------------------------------------------------------------
# merge / hygiene / blocking


def merge_gb_tor(gb, tor):
    """Column-merge glueball and tor channels into 'gbtor' (reference:
    merge_gb_tor.py).  Requires identical time grids; configurations
    must match exactly per replica pair (paired in file order)."""
    if not np.array_equal(gb.tsl, tor.tsl):
        raise ValueError("gb/tor time grids differ; cannot merge")
    if len(gb.replicas) != len(tor.replicas):
        raise ValueError(
            "gb has %d replicas, tor %d; cannot pair them (pass the tor "
            "chunks in the same order)" % (len(gb.replicas), len(tor.replicas))
        )
    replicas = []
    for (rn, ic, dgb), (rn2, ic2, dtor) in zip(gb.replicas, tor.replicas):
        if not np.array_equal(ic, ic2):
            missing_tor = sorted(set(ic.tolist()) - set(ic2.tolist()))
            missing_gb = sorted(set(ic2.tolist()) - set(ic.tolist()))
            raise ValueError(
                "gb/tor configuration sets differ for replicas %s/%s "
                "(the reference merge requires identical grids); "
                "measured by gb only: %s; measured by tor only: %s"
                % (rn, rn2, missing_gb, missing_tor)
            )
        replicas.append((rn, ic, np.concatenate([dgb, dtor], axis=2)))
    stem = gb.stem
    out = OneptChannel(stem, gb.ename, gb.tsl, replicas, gb.description + " | merged with tor")
    out.nops = gb.nops + tor.nops
    return out


def pool_replicas_list(replicas, label):
    """Merge replicas into one, ordered by configuration id (the
    reference's merge_single_run semantics for chunks of one run)."""
    ic = np.concatenate([r[1] for r in replicas])
    dat = np.concatenate([r[2] for r in replicas], axis=0)
    order = np.argsort(ic)
    return [(label, ic[order], dat[order])]


def load_input_groups(groups):
    """Load -i (or --tor) argument groups. Each group is one measurement
    stream: the files within it must be the same channel with the same
    time grid and ensemble, and are pooled into a single replica ordered
    by configuration id.  Different groups are independent runs
    (replicas) and may share configuration numbering.  Returns
    (channel fields, OneptChannel)."""
    fields = None
    chan = None
    seen_rn = {}
    for gi, files in enumerate(groups):
        print("loading replica group %d/%d (%d files): %s"
              % (gi + 1, len(groups), len(files), os.path.basename(os.path.dirname(files[0]))),
              flush=True)
        f_g = parse_stem(files[0])
        c = load_onept(files[0])
        for f in files[1:]:
            c2 = load_onept(f)
            if parse_stem(f) != f_g:
                raise ValueError("group mixes channels: %s vs %s" % (files[0], f))
            if not np.array_equal(c2.tsl, c.tsl):
                raise ValueError("group files have different time grids: %s" % f)
            if c2.ename != c.ename:
                raise ValueError("group files have different ensemble names: %s" % f)
            c.replicas.extend(c2.replicas)
        if len(files) > 1:
            c.replicas = pool_replicas_list(c.replicas, "g%d" % (gi + 1))
        for ri, (rn, ic, dat) in enumerate(c.replicas):
            if rn in seen_rn:
                rn = "%s_%d" % (rn, gi + 1)
            seen_rn[rn] = True
            c.replicas[ri] = (rn, ic, dat)
        if fields is None:
            fields, chan = f_g, c
        else:
            if f_g != fields:
                raise ValueError("input groups mix channels: %s vs %s" % (fields, f_g))
            if not np.array_equal(c.tsl, chan.tsl):
                raise ValueError("input groups have different time grids")
            if c.ename != chan.ename:
                raise ValueError("input groups have different ensemble names")
            chan.replicas.extend(c.replicas)
    return fields, chan


def config_hygiene(channel, exclude, multiplicity, keep_all):
    """Reference hygiene: drop configurations that are not multiples of
    1000 (loudly, unless keep_all), apply the exclude list, divide ids
    by the multiplicity, detect doublers."""
    out = []
    for rname, icnfg, dat in channel.replicas:
        if keep_all:
            mask = np.ones(len(icnfg), dtype=bool)
        else:
            bad = np.mod(icnfg, 1000) != 0
            if bad.any():
                print(
                    "WARNING: replica %s: dropping non-standard configuration ids %s"
                    % (rname, icnfg[bad]), flush=True
                )
            mask = ~bad
        if exclude:
            mask = mask & ~np.isin(icnfg, np.asarray(exclude, dtype=icnfg.dtype))
        ic = icnfg[mask] // multiplicity
        u, c = np.unique(ic, return_counts=True)
        if (c > 1).any():
            raise ValueError(
                "replica %s: configurations measured more than once: %s "
                "(the reference calls this 'analysis is doomed to fail')"
                % (rname, u[c > 1])
            )
        out.append((rname, ic, dat[mask]))
    channel.replicas = out
    return channel


def block_onept(channel, binsize):
    """Block the 1pt BEFORE the 2pt construction (reference order).
    Full bins only; leftover configurations are dropped (loudly)."""
    if binsize <= 1:
        return channel
    out = []
    for rname, icnfg, dat in channel.replicas:
        n = len(icnfg) // binsize * binsize
        if n != len(icnfg):
            print(
                "WARNING: replica %s: dropping %d leftover configurations "
                "(binsize %d does not divide %d)" % (rname, len(icnfg) - n, binsize, len(icnfg)),
                flush=True
            )
        d = dat[:n].reshape(n // binsize, binsize, dat.shape[1], dat.shape[2]).mean(axis=1)
        ic = icnfg[:n].reshape(n // binsize, binsize)[:, 0]
        out.append((rname, ic, d))
    channel.replicas = out
    return channel


# ---------------------------------------------------------------------------
# pair construction (reference: source_average.py, generalized to the grid)


def build_pairs(tsl, Lt, taumin, taumax, mode, dtau_max):
    """For each separation tau: pairs (t0, t1) = (c+i, c-(tau-i)) with
    i in [floor(tau/2), tau-1] (mode 'srcavr') or only the middle
    pair(s) (mode 'middle'), restricted to times present in tsl and to
    the dtau_max cutoff.  Returns list of (tau, [(i, t0, t1), ...])."""
    c = Lt // 2 - 1
    grid = set(int(t) for t in tsl)
    pairs = []
    for tau in range(taumin, taumax):
        if mode == "middle":
            if tau % 2 == 0:
                ilist = [tau // 2]
            else:
                ilist = [tau // 2, tau // 2 + 1]
        else:
            ilist = list(range(tau // 2, tau))
        h = []
        for i in ilist:
            if i >= dtau_max or (tau - i) >= dtau_max:
                continue
            t0, t1 = c + i, c - (tau - i)
            if t0 in grid and t1 in grid:
                h.append((i, t0, t1))
        if h:
            pairs.append((tau, h))
    return pairs


# ---------------------------------------------------------------------------
# the 2pt kernel (reference: the four einsums of source_average.py; with
# the re/im parts summed this is the real, pair- and index-symmetrized
# kernel  0.5*(Re[O_a(t0) conj(O_b(t1))] + Re[O_a(t1) conj(O_b(t0))]) )


def twopt_per_config(dat, id0, id1, ops):
    """dat: [ncfg, ntimes, nops] complex (already VEV-subtracted).
    id0/id1: time indices per pair.  ops: selected operator indices.
    Returns [ncfg, npairs, len(ops), len(ops)] real."""
    X0 = dat[:, id0, :][:, :, ops]  # operators at t0, per pair
    X1 = dat[:, id1, :][:, :, ops]  # operators at t1, per pair
    t1 = np.einsum("ika,ikb->ikab", X0, np.conj(X1))
    t2 = np.einsum("ika,ikb->ikab", X1, np.conj(X0))
    t3 = np.einsum("ikb,ika->ikba", X0, np.conj(X1))
    t4 = np.einsum("ikb,ika->ikba", X1, np.conj(X0))
    return np.real(0.25 * (t1 + t2 + t3 + t4))


# ---------------------------------------------------------------------------
# backends


def build_pyobs(channel, pairlist, vev, average_mode):
    """Reference construction with pyobs: per tau one observable with one
    create per replica (rname), then the source average.

    The final (ntau, nops, nops) observable is assembled directly from
    per-config samples (one create per replica) instead of
    pyobs.stack(corr): stack materializes dense full gradients of size
    (ntau*nops^2) x (nops^2) per input, which is quadratic and exceeds
    any container limit at 66 operators."""
    import pyobs

    ename = channel.ename
    tsl = channel.tsl
    ops = channel.selected_ops
    # VEV subtraction: per-time, per-op mean over ALL configurations
    if vev:
        alldat = np.concatenate([dat for _, _, dat in channel.replicas], axis=0)
        mean = alldat.mean(axis=0)
        data = [dat - mean[None, :, :] for _, _, dat in channel.replicas]
    else:
        data = [dat for _, _, dat in channel.replicas]
    reps = [(rname, ic) for rname, ic, _ in channel.replicas]
    acc = [[] for _ in reps]  # per replica: list of (nelem, ncfg) per tau
    vals = []                  # per tau: selected running-average means
    import time
    t_start = time.time()
    for itau, (tau, h) in enumerate(pairlist):
        id0 = np.array([np.where(tsl == t0)[0][0] for _, t0, _ in h])
        id1 = np.array([np.where(tsl == t1)[0][0] for _, _, t1 in h])
        o = pyobs.observable(description="2pt tau=%d" % tau)
        for (rname, ic, _), dsub in zip(channel.replicas, data):
            d2 = twopt_per_config(dsub, id0, id1, ops)
            o.create(
                ename,
                [d2.flatten()],
                icnfg=[list(ic)],
                rname=rname,
                shape=(len(h), len(ops), len(ops)),
            )
        v, samples = _average_pyobs(o, average_mode)
        vals.append(v)
        for k, s in enumerate(samples):
            acc[k].append(s)
        print("  tau %2d/%d (%2d pairs) done, elapsed %6.1fs"
              % (itau + 1, len(pairlist), len(h), time.time() - t_start), flush=True)
    nt = len(pairlist)
    out = pyobs.observable(description="2pt source-averaged (%s)" % channel.stem)
    for k, (rname, ic) in enumerate(reps):
        S = np.stack(acc[k], axis=0)  # (ntau, nelem, ncfg)
        out.create(
            ename,
            [np.transpose(S, (2, 0, 1)).flatten()],
            icnfg=[list(ic)],
            rname=rname,
            shape=(nt, len(ops), len(ops)),
        )
    # sanity: the reconstructed means must match the selected values
    mm = np.asarray(out.mean).reshape(nt, len(ops), len(ops))
    assert np.max(np.abs(mm - np.stack(vals, axis=0))) < 1e-12, \
        "sample reconstruction inconsistent with selected averages"
    return out


def _average_pyobs(Ct, average_mode):
    """Reference source average (weighted running average with the
    1.5-sigma stopping rule) or plain equal-weight mean.

    Evaluated without pyobs.cumsum/derived observables: pyobs.cumsum
    materializes a dense full gradient of (npairs*nops^2)^2 elements
    (9.7 GB at 8 pairs x 66 operators, 73 GB at 22 pairs). Here the rule
    inputs (running-average values, pair errors) are computed with the
    identical numpy expressions, so the stopping decisions are
    bit-identical to the reference formula; the selected running
    average's per-config samples are reconstructed directly, so the
    output means/deltas agree with the reference-derived observables
    to roundoff (~1e-15 relative).

    Returns (values, samples): values (m0, m1) selected means;
    samples list of (nelem, ncfg) arrays, one per replica of Ct."""
    (n, m0, m1) = Ct.shape
    assert m0 == m1
    c = np.asarray(Ct.mean)
    nelem = m0 * m1
    if n == 1 or average_mode == "plain":
        w = np.ones_like(c)
    else:
        [_, dc] = Ct.error()
        w = 1.0 / dc ** 2
    W = np.cumsum(w, axis=0)
    a = np.cumsum(c * w, axis=0) / W  # running weighted average
    if n == 1 or average_mode == "plain":
        stop = np.full((m0, m1), n - 1, dtype=int)
    else:
        mask = np.fabs(a - c) - 1.5 * dc > 0
        if len(np.unique(mask)) == 1:
            # reference fast path: uniform mask -> last pair for all
            stop = np.full((m0, m1), n - 1, dtype=int)
        else:
            # reference semantics: np.where(np.cumsum(mask)==1) has length 1
            # only if the first True is immediately followed by another True
            # (or is the last pair); otherwise the last pair is used.
            one = np.cumsum(mask, axis=0) == 1
            stop = np.where(one.sum(axis=0) == 1, one.argmax(axis=0), n - 1)
    vals = np.take_along_axis(a, stop[None, :, :], axis=0)[0]
    samples = []
    stop_flat = stop.reshape(nelem)
    elem = np.arange(nelem)
    for dd in Ct.delta.values():
        D = np.asarray(dd.delta).reshape(n, nelem, -1)
        raw = c.reshape(n, nelem, 1) + D  # per-config pair values
        cum = np.cumsum(raw * w.reshape(n, nelem, 1), axis=0) / W.reshape(n, nelem, 1)
        samples.append(cum[stop_flat, elem])
    return vals, samples


def build_pyerrors(channel, pairlist, vev, average_mode, stau=1.5):
    """Same construction with pyerrors.  Configurations of all replicas
    are pooled into one sample list per observable (disjoint config
    ids), mirroring the pyobs multi-replica ensemble mean."""
    import pyerrors

    ename = channel.ename
    tsl = channel.tsl
    ops = channel.selected_ops
    reps = channel.replicas
    # replicas may share configuration numbering (independent runs over
    # the same ensemble): pyerrors needs distinct ensemble names per stream
    if len(reps) > 1:
        names = [("%s_%s" % (ename, re.sub(r"\W+", "_", rn))) for rn, _, _ in reps]
    else:
        names = [ename]
    if vev:
        alldat = np.concatenate([dat for _, _, dat in reps], axis=0)
        mean = alldat.mean(axis=0)
        data = [(rn, ic, dat - mean[None, :, :]) for rn, ic, dat in reps]
    else:
        data = reps
    if average_mode == "cumsum":
        print(
            "WARNING: the cumsum source average is error-based (per-pair gamma "
            "errors and the 1.5-sigma stopping rule); its outcome depends on the "
            "library's error estimator. The pyobs backend is the bit-exact "
            "replication of the reference; the pyerrors backend reproduces the "
            "same rule but can stop at different pairs (measured: with few "
            "configurations the results differ substantially between backends, "
            "while the plain mode is exact across backends).", flush=True
        )
    total = sum(len(h) for _, h in pairlist)
    if total * len(ops) ** 2 > 500000:
        print(
            "WARNING: pyerrors backend will build %d observables; this may "
            "be slow (consider --ops subsetting or the pyobs backend)" % (total * len(ops) ** 2),
            flush=True
        )
    corr = []
    for tau, h in pairlist:
        id0 = np.array([np.where(tsl == t0)[0][0] for _, t0, _ in h])
        id1 = np.array([np.where(tsl == t1)[0][0] for _, _, t1 in h])
        npair = len(h)
        # per pair, per element: pooled samples
        mat = np.empty((npair, len(ops), len(ops)), dtype=object)
        for k in range(npair):
            d2s = [
                twopt_per_config(dsub, id0[k : k + 1], id1[k : k + 1], ops)[:, 0]
                for _, _, dsub in data
            ]
            for a in range(len(ops)):
                for b in range(len(ops)):
                    # one Obs per replica stream (distinct ensemble names;
                    # pyerrors forbids one Obs over multiple ensembles),
                    # combined with configuration-count weights -> the
                    # pooled mean, mirroring the pyobs replica semantics
                    reps_obs = []
                    ncfgs = []
                    for (rn, ic, _), d2, nm in zip(data, d2s, names):
                        reps_obs.append(
                            pyerrors.Obs([[float(x) for x in d2[:, a, b]]], [nm], idl=[list(ic)])
                        )
                        ncfgs.append(len(ic))
                    tot = float(sum(ncfgs))
                    combined = None
                    for o_r, n_r in zip(reps_obs, ncfgs):
                        term = (n_r / tot) * o_r
                        combined = term if combined is None else combined + term
                    mat[k, a, b] = combined
        corr.append(_average_pyerrors(mat, average_mode, stau))
    Ct = np.empty((len(pairlist), len(ops), len(ops)), dtype=object)
    for i, m in enumerate(corr):
        Ct[i] = m
    return Ct


def _average_pyerrors(mat, average_mode, stau):
    """Reference source average on a (npairs, n, n) object array of Obs."""
    npair, n, _ = mat.shape
    if npair == 1:
        return mat[0]
    for o in mat.flat:
        o.gamma_method(S=stau)
    if average_mode == "plain":
        out = np.empty((n, n), dtype=object)
        for a in range(n):
            for b in range(n):
                s = mat[0, a, b]
                for k in range(1, npair):
                    s = s + mat[k, a, b]
                out[a, b] = s / float(npair)
        return out
    dc = np.empty((npair, n, n))
    for k in range(npair):
        for a in range(n):
            for b in range(n):
                dc[k, a, b] = mat[k, a, b].dvalue
    out = np.empty((n, n), dtype=object)
    for a in range(n):
        for b in range(n):
            w = 1.0 / dc[:, a, b] ** 2
            run = []
            s = None
            sw = 0.0
            for k in range(npair):
                term = mat[k, a, b] * w[k]
                s = term if s is None else s + term
                sw += w[k]
                run.append(s / sw)
            c = np.array([mat[k, a, b].value for k in range(npair)])
            av = np.array([o.value for o in run])
            mask = np.fabs(av - c) - 1.5 * dc[:, a, b] > 0
            if len(np.unique(mask)) == 1:
                out[a, b] = run[-1]
            else:
                idx = np.where(np.cumsum(mask) == 1)[0]
                out[a, b] = run[idx[0]] if len(idx) == 1 else run[-1]
    return out


# ---------------------------------------------------------------------------
# output


def output_name(channel_fields, tag, binsize, srcavr, suffix, fmt):
    ext = ".pyobs" if fmt == "pyobs" else ".json.gz"
    s = "2pt_%s_%s" % (tag, channel_fields)
    if binsize > 1:
        s += "_blocked%d" % binsize
    if srcavr:
        s += "_srcavr"
    if suffix:
        s += suffix
    return s + ext


def save_pyobs(fname, Ct, meta):
    import pyobs

    save = {
        "Ct": Ct,
        "tausl": np.asarray(meta["tausl"]),
        "tausl_n": np.asarray(meta["tausl_n"]),
        "Nops": meta["Nops"],
        "selected_ops": np.asarray(meta["selected_ops"]),
        "tsl": np.asarray(meta["tsl"]),
    }
    for k in ("Lt", "taumin", "taumax", "vev", "pairs", "average", "binsize", "ename", "tag"):
        save[k] = meta[k]
    for k in ("operator_labels", "operator_ids", "blocking_levels",
              "operator_table", "blocking_iterations"):
        if k in meta:
            save[k] = meta[k]
    with _context_quiet():
        pyobs.IO.save(fname, save)


def save_pyerrors(fname, Ct, meta):
    import pyerrors.input.json as peinput

    desc = meta["description"] + " | META " + json.dumps(
        {
            "tausl": [int(x) for x in meta["tausl"]],
            "tausl_n": [int(x) for x in meta["tausl_n"]],
            "Nops": meta["Nops"],
            "selected_ops": [int(x) for x in meta["selected_ops"]],
            "tsl": [int(x) for x in meta["tsl"]],
            "Lt": meta["Lt"],
            "taumin": meta["taumin"],
            "taumax": meta["taumax"],
            "vev": meta["vev"],
            "pairs": meta["pairs"],
            "average": meta["average"],
            "binsize": meta["binsize"],
            "ename": meta["ename"],
            "tag": meta["tag"],
        }
    )
    peinput.dump_to_json([Ct], fname, description=desc)


# ---------------------------------------------------------------------------


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("-i", "--input", action="append", nargs="+", required=True,
                    help="1pt file(s) of one channel (.pyobs/.json.gz). Each -i "
                         "occurrence is ONE measurement stream: files within it "
                         "(chunks of one run) are pooled. Repeat -i for independent "
                         "runs (replicas); config numbering may then overlap.")
    ap.add_argument("--tor", action="append", nargs="+", default=None,
                    help="tor 1pt file(s), grouped like -i; the k-th --tor group "
                         "pairs with the k-th -i group (pass them in the same order)")
    ap.add_argument("-o", "--output-dir", default=".")
    ap.add_argument("--format", choices=["pyobs", "pyerrors", "both"], default="both")
    ap.add_argument("--Lt", type=int, required=True,
                    help="temporal lattice extent (the reference pairs around Lt/2-1)")
    ap.add_argument("--taumin", type=int, default=2)
    ap.add_argument("--taumax", type=int, default=46)
    ap.add_argument("--binsize", type=int, default=1, help="block the 1pt before the 2pt construction")
    ap.add_argument("--ops", default=None,
                    help="csv of selected operator indices (default: all)")
    ap.add_argument("--vev", choices=["auto", "none", "all"], default="auto",
                    help="vacuum subtraction: per-time complex sample mean")
    ap.add_argument("--pairs", choices=["srcavr", "middle"], default="srcavr")
    ap.add_argument("--dtau-max", type=int, default=60)
    ap.add_argument("--average-mode", choices=["cumsum", "plain"], default="cumsum",
                    help="source average: reference weighted-cumsum rule or plain mean")
    ap.add_argument("--ename", default=None, help="override the ensemble name")
    ap.add_argument("--tag", choices=["gb", "tor", "gbtor", "auto"], default="auto")
    ap.add_argument("--suffix", default="", help="extra tag appended to the output name")
    ap.add_argument("--pool", action="store_true",
                    help="pool all input files into a single replica (chunks of ONE "
                         "measurement run; the reference merges such chunks before "
                         "creating one replica per run). Without it, each input file "
                         "is a separate replica (independent runs).")
    ap.add_argument("--config-multiplicity", type=int, default=1)
    ap.add_argument("--exclude", default=None, help="csv of configuration ids to exclude")
    ap.add_argument("--keep-all", action="store_true",
                    help="keep configurations whose ids are not multiples of 1000")
    args = ap.parse_args()

    fields, chan = load_input_groups(args.input)
    torchan = None
    if args.tor:
        tor_fields, torchan = load_input_groups(args.tor)
        if tor_fields != fields:
            raise ValueError("--tor channel differs from the -i channel")
    if args.ename:
        chan.ename = args.ename

    if args.pool:
        chan.replicas = pool_replicas_list(chan.replicas, "pooled")
        if torchan is not None:
            torchan.replicas = pool_replicas_list(torchan.replicas, "pooled")

    exclude = [int(x) for x in args.exclude.split(",")] if args.exclude else []
    chan = config_hygiene(chan, exclude, args.config_multiplicity, args.keep_all)
    if torchan is not None:
        torchan = config_hygiene(torchan, exclude, args.config_multiplicity, args.keep_all)
        chan = merge_gb_tor(chan, torchan)
        tag = "gbtor"
    else:
        tag = args.tag

    chan = block_onept(chan, args.binsize)
    if chan.nops == 0 or not chan.replicas:
        raise ValueError("no configurations left after hygiene")

    if args.ops:
        ops = [int(x) for x in args.ops.split(",")]
        for o in ops:
            if o < 0 or o >= chan.nops:
                raise ValueError("operator index %d out of range (0..%d)" % (o, chan.nops - 1))
    else:
        ops = list(range(chan.nops))
    chan.selected_ops = ops

    if tag == "auto":
        base = os.path.basename(args.input[0][0])
        if "1ptTor_" in base or "_tor_" in base:
            tag = "tor"
        else:
            tag = "gb"

    vev = args.vev == "all" or (args.vev == "auto" and channel_is_vev(fields))

    pairlist = build_pairs(chan.tsl, args.Lt, args.taumin, args.taumax, args.pairs, args.dtau_max)
    if not pairlist:
        raise ValueError("no usable time pairs for the given grid and ranges")

    srcavr = args.pairs == "srcavr"
    # operator identification: labels per operator index (full length,
    # indexed by selected_ops).  Parsed from the 1pt descriptions;
    # channels whose inputs carry no identification (e.g. synthetic
    # test data) omit the keys with a warning.
    op_labels = None
    opmeta_gb = parse_operator_meta([chan.description], required=False)
    if opmeta_gb is not None:
        is_tor_chan = "Tor id=" in (chan.description or "")
        op_labels, op_ids_l, op_levels = operator_meta_lists(opmeta_gb, tor=is_tor_chan)
        op_table = dict((str(k), v) for k, v in opmeta_gb["table"].items())
        if torchan is not None and not is_tor_chan:
            opmeta_tor = parse_operator_meta([torchan.description])
            tl, ti, tv = operator_meta_lists(opmeta_tor, tor=True)
            op_labels += tl
            op_ids_l += ti
            op_levels += tv
            op_table.update((str(k), v) for k, v in opmeta_tor["table"].items())
        if len(op_labels) != chan.nops:
            raise ValueError("operator identification gives %d labels but the "
                                 "channel has %d operators" % (len(op_labels), chan.nops))
    else:
        print("WARNING: no operator identification in the 1pt descriptions; "
              "operator_labels omitted", flush=True)
    meta = {
        "tausl": [tau for tau, _ in pairlist],
        "tausl_n": [len(h) for _, h in pairlist],
        "Nops": chan.nops,
        "selected_ops": ops,
        "tsl": list(int(t) for t in chan.tsl),
        "Lt": args.Lt,
        "taumin": args.taumin,
        "taumax": args.taumax,
        "vev": vev,
        "pairs": args.pairs,
        "average": args.average_mode,
        "binsize": args.binsize,
        "ename": chan.ename,
        "tag": tag,
        "description": chan.description,
    }
    if op_labels is not None:
        meta["operator_labels"] = op_labels
        meta["operator_ids"] = op_ids_l
        meta["blocking_levels"] = op_levels
        meta["operator_table"] = op_table
        meta["blocking_iterations"] = opmeta_gb["blocking"]

    os.makedirs(args.output_dir, exist_ok=True)
    fmts = [args.format] if args.format != "both" else ["pyobs", "pyerrors"]
    for fmt in fmts:
        out = os.path.join(args.output_dir, output_name(fields, tag, args.binsize, srcavr, args.suffix, fmt))
        if fmt == "pyobs":
            Ct = build_pyobs(chan, pairlist, vev, args.average_mode)
            if os.path.exists(out):
                os.remove(out)
            save_pyobs(out, Ct, meta)
        else:
            Ct = build_pyerrors(chan, pairlist, vev, args.average_mode)
            save_pyerrors(out, Ct, meta)
        print("Wrote", out, flush=True)
    print(
        "channel %s | tag %s | ops %d/%d | vev %s | pairs %s | %d taus | %s"
        % (fields, tag, len(ops), chan.nops, vev, args.pairs, len(pairlist), args.average_mode),
        flush=True
    )


if __name__ == "__main__":
    main()
