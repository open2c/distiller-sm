"""P(s) with blacklisted regions removed, in the same format as `pairtools scaling`.

Pairs with either side inside a blacklisted interval are dropped, and the
normalisation (n_bp2, the number of locus pairs per distance bin) is computed
over non-blacklisted bases only. Whole chromosomes are kept as single regions,
so pairs spanning a blacklisted gap still count towards cis P(s) (which a
chromosome-splitting --view would discard as "trans").

For a chromosome split into unmasked segments S_1..S_n, the number of locus
pairs at distance [a, b) with both loci unmasked is
    sum_k A_same(L_k) + sum_{k<l} A_diff(S_k, S_l),
using pairtools' own area functions.
"""
import argparse
import sys

import bioframe
import numpy as np
import pandas as pd
from pairtools.lib.scaling import (
    _contact_areas_diff_reg,
    compute_scaling,
    contact_areas_same_reg,
)


def load_inputs(chromsizes_path, blacklist_path):
    chromsizes = pd.read_table(
        chromsizes_path, header=None, usecols=[0, 1], names=["chrom", "length"]
    )
    chromsizes = chromsizes.set_index("chrom")["length"].astype(np.int64)
    full = pd.DataFrame(
        {"chrom": chromsizes.index, "start": 0, "end": chromsizes.values}
    )

    if blacklist_path:
        bl = pd.read_table(
            blacklist_path, header=None, usecols=[0, 1, 2],
            names=["chrom", "start", "end"], comment="#",
        )
        bl = bl[~bl.chrom.astype(str).str.startswith(("track", "browser"))]
        bl = bl.astype({"start": np.int64, "end": np.int64})
        bl = bl[bl.chrom.isin(chromsizes.index)].copy()
        bl["end"] = np.minimum(bl["end"].values, chromsizes.loc[bl.chrom].values)
        bl = bl[bl.end > bl.start]
        bl = bioframe.merge(bl)[["chrom", "start", "end"]] if len(bl) else bl
    else:
        bl = pd.DataFrame(columns=["chrom", "start", "end"])

    segs = bioframe.subtract(full, bl) if len(bl) else full.copy()
    segs = segs.sort_values(["chrom", "start"]).reset_index(drop=True)
    return chromsizes, bl, segs


def make_filter(bl):
    """Return filter_f for compute_scaling: drop pairs with a side in the blacklist."""
    by_chrom = {
        c: (g.start.values.astype(np.int64), g.end.values.astype(np.int64))
        for c, g in bl.sort_values(["chrom", "start"]).groupby("chrom")
    }

    def masked(chroms, pos):
        out = np.zeros(len(pos), dtype=bool)
        x = pos.astype(np.int64) - 1  # .pairs positions are 1-based; BED is 0-based
        for c, (st, en) in by_chrom.items():
            sel = np.flatnonzero(chroms == c)
            if len(sel) == 0:
                continue
            idx = np.searchsorted(st, x[sel], side="right") - 1
            ok = idx >= 0
            hit = np.zeros(len(sel), dtype=bool)
            hit[ok] = x[sel][ok] < en[idx[ok]]
            out[sel] = hit
        return out

    def filter_f(df):
        keep = ~(
            masked(df.chrom1.values, df.pos1.values)
            | masked(df.chrom2.values, df.pos2.values)
        )
        return df[keep]

    return filter_f


def masked_areas(min_dist, max_dist, starts, ends):
    """Locus pairs with separation in [min_dist, max_dist) and both loci in segments."""
    min_dist = np.asarray(min_dist, dtype=float)[:, None]
    max_dist = np.asarray(max_dist, dtype=float)[:, None]
    starts = np.asarray(starts, dtype=float)
    ends = np.asarray(ends, dtype=float)
    area = contact_areas_same_reg(min_dist, max_dist, (ends - starts)[None, :]).sum(1)
    k, l = np.triu_indices(len(starts), k=1)
    for chunk in np.array_split(np.arange(len(k)), max(1, len(k) // 20000)):
        kk, ll = k[chunk], l[chunk]
        area += _contact_areas_diff_reg(
            min_dist, max_dist,
            starts[kk][None, :], ends[kk][None, :],
            starts[ll][None, :], ends[ll][None, :],
        ).sum(1)
    return np.maximum(area, 0)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pairs")
    p.add_argument("--chromsizes", required=True)
    p.add_argument("--blacklist", default="")
    p.add_argument("--dist-range", nargs=2, type=int, required=True)
    p.add_argument("--n-dist-bins-decade", type=int, default=10)
    p.add_argument("--nproc-in", type=int, default=3)
    p.add_argument("-o", "--output", required=True)
    a = p.parse_args()

    chromsizes, bl, segs = load_inputs(a.chromsizes, a.blacklist)
    masked_bp = (bl.end - bl.start).sum() if len(bl) else 0
    print(
        f"blacklist: {len(bl)} merged intervals, {masked_bp:,} bp "
        f"({masked_bp / chromsizes.sum():.2%} of genome)",
        file=sys.stderr,
    )

    cis, trans = compute_scaling(
        a.pairs,
        chromsizes=chromsizes,
        dist_range=tuple(a.dist_range),
        n_dist_bins_decade=a.n_dist_bins_decade,
        filter_f=make_filter(bl) if len(bl) else None,
        nproc_in=a.nproc_in,
    )

    # Replace n_bp2 with areas over non-blacklisted bases only.
    seg_by_chrom = {c: g for c, g in segs.groupby("chrom")}
    bins = cis[["min_dist", "max_dist"]].drop_duplicates()
    for chrom, idx in cis.groupby("chrom1").groups.items():
        g = seg_by_chrom.get(chrom)
        if g is None:
            area = np.zeros(len(bins))
        else:
            area = masked_areas(bins.min_dist, bins.max_dist, g.start.values, g.end.values)
        lut = pd.Series(area, index=pd.MultiIndex.from_frame(bins))
        rows = cis.loc[idx]
        cis.loc[idx, "n_bp2"] = lut.reindex(
            pd.MultiIndex.from_frame(rows[["min_dist", "max_dist"]])
        ).values

    unmasked = (segs.end - segs.start).groupby(segs.chrom).sum()
    trans["n_bp2"] = (
        trans.chrom1.map(unmasked).fillna(0).values
        * trans.chrom2.map(unmasked).fillna(0).values
    )

    pd.concat([cis, trans]).to_csv(a.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
