#!/usr/bin/env python3
"""compPASS v3.0 - pool replicate bigWigs by summing them base by base (e.g. replicate 3'-end count tracks of
PRO-seq / ChRO-seq, one strand at a time), so pooled replicates can be run through compPASS nascent mode like one
deeper sample. Summing raw count tracks pools the libraries; the pooled track is then normalized by compPASS as usual.

Usage
  python3 pool_bigwigs.py --out pooled_plus.bw rep1_plus.bw rep2_plus.bw rep3_plus.bw
  python3 pool_bigwigs.py --out pooled_minus.bw rep1_minus.bw rep2_minus.bw rep3_minus.bw
"""
import argparse, sys
import numpy as np
try:
    import pyBigWig
except ImportError:
    sys.exit("pyBigWig is required (conda install -c bioconda pybigwig)")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("inputs", nargs="+")
    a = ap.parse_args()
    bws = [pyBigWig.open(f) for f in a.inputs]
    chroms = {}
    for bw in bws:
        for c, L in bw.chroms().items():
            if chroms.setdefault(c, L) != L:
                sys.exit(f"chromosome {c} has different lengths in the inputs")
    out = pyBigWig.open(a.out, "w")
    out.addHeader(list(chroms.items()))
    total = 0.0
    for c in chroms:
        pos, dv = [], []
        for bw in bws:
            if c not in bw.chroms():
                continue
            iv = bw.intervals(c)
            if not iv:
                continue
            x = np.asarray(iv, dtype=np.float64)
            pos += [x[:, 0], x[:, 1]]
            dv += [x[:, 2], -x[:, 2]]
        if not pos:
            continue
        pos = np.concatenate(pos).astype(np.int64); dv = np.concatenate(dv)
        o = np.argsort(pos, kind="stable"); pos, dv = pos[o], dv[o]
        upos, idx = np.unique(pos, return_index=True)
        val = np.round(np.cumsum(np.add.reduceat(dv, idx)), 6)       # value on [upos[i], upos[i+1])
        st, en, v = upos[:-1], upos[1:], val[:-1]
        keep = v != 0
        st, en, v = st[keep], en[keep], v[keep]
        if len(v) == 0:
            continue
        # merge adjacent intervals with the same value
        brk = np.ones(len(v), bool); brk[1:] = (st[1:] != en[:-1]) | (v[1:] != v[:-1])
        g = np.cumsum(brk) - 1
        s2 = st[brk]; e2 = np.zeros(len(s2), np.int64); np.maximum.at(e2, g, en); v2 = v[brk]
        out.addEntries([c] * len(s2), s2.tolist(), ends=e2.tolist(), values=v2.astype(float).tolist())
        total += float(np.abs((e2 - s2) * v2).sum())
    out.close()
    print(f" - pooled {len(bws)} bigWigs into {a.out} (total |signal| x bp = {total:.0f})")


if __name__ == "__main__":
    main()
