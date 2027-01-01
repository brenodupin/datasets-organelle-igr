"""Find the ORFs that `tigre clean` removed, and split IGRs at them.

Used by st_orfs.py, st_jakobids.py and st_divconv_lineages.py.
"""

TYPES = {"gene", "tRNA", "rRNA"}
ORF_NAMES = ("Name=ORF", "Name=orf")  # same strings as `filter_orfs` in TIGRE 3.0.0


def load_orfs(path):
    """Removed ORFs of one record: sorted [(start, end, strand)], repeats dropped."""
    out = set()
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line[0] == "#" or "ame=" not in line:
                continue
            r = line.rstrip("\n").split("\t")
            if r[2] in TYPES and any(n in r[8] for n in ORF_NAMES):
                out.add((int(r[3]), int(r[4]), r[6]))
    return sorted(out, key=lambda o: (o[0], -o[1]))


def orfs_in(orfs, start, end, size):
    """ORFs sharing at least 1 bp with an IGR. IGRs across the origin end beyond `size`."""
    both = orfs + [(s + size, e + size, x) for s, e, x in orfs] if end > size else orfs
    return [o for o in both if o[0] <= end and o[1] >= start]


def split_igr(orfs, start, end, polarity):
    """[(polarity, length)] of the pieces left when the ORFs count as genes."""
    pieces, cursor, left = [], start - 1, polarity[0]
    for s, e, strand in orfs:
        if e <= cursor:
            continue
        if s - 1 > cursor:
            pieces.append((left + strand, s - 1 - cursor))
        cursor, left = e, strand
    if end > cursor:
        pieces.append((left + polarity[1], end - cursor))
    return pieces
