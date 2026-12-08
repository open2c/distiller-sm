"""Blacklist lookup for `pairtools select --startup-code`.

Example:
    pairtools select \
        --startup-code 'import sys; sys.path.insert(0, "workflow/scripts"); \
from blacklist_lookup import load_blacklist; in_blacklist = load_blacklist("bl.bed")' \
        --output-rest blacklisted.pairs.gz \
        'not (in_blacklist(chrom1, pos1) or in_blacklist(chrom2, pos2))'

.pairs positions are 1-based and BED intervals 0-based half-open, so a pair side at
`pos` is blacklisted when start < pos <= end. An empty file (e.g. /dev/null) gives an
empty blacklist, so nothing is removed.
"""
import bisect
import gzip
import sys


def read_merged_intervals(path):
    """Return {chrom: (starts, ends)} with sorted, merged intervals."""
    opener = gzip.open if path.endswith(".gz") else open
    raw = {}
    with opener(path, "rt") as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.split("\t")
            raw.setdefault(fields[0], []).append((int(fields[1]), int(fields[2])))

    merged = {}
    for chrom, ivals in raw.items():
        ivals.sort()
        starts, ends = [], []
        for s, e in ivals:
            if starts and s <= ends[-1]:
                ends[-1] = max(ends[-1], e)
            else:
                starts.append(s)
                ends.append(e)
        merged[chrom] = (starts, ends)
    return merged


def load_blacklist(path):
    """Return in_blacklist(chrom, pos) -> bool for 1-based .pairs positions."""
    intervals = read_merged_intervals(path)
    n = sum(len(s) for s, _ in intervals.values())
    bp = sum(e - s for st, en in intervals.values() for s, e in zip(st, en))
    print(
        f"blacklist_lookup: {n} merged intervals, {bp:,} bp from {path}",
        file=sys.stderr,
    )

    def in_blacklist(chrom, pos):
        ivals = intervals.get(chrom)
        if ivals is None:
            return False
        starts, ends = ivals
        i = bisect.bisect_left(starts, pos) - 1  # last interval with start < pos
        return i >= 0 and pos <= ends[i]

    return in_blacklist
