"""Measure what fraction of the query TRB junctions appear in the DeWitt public-TCR index.

Usage:
    python -I tools/measure_coverage.py <query.tsv> <pubtcrs_matrix.txt> <out_hits.tsv>

Two coverage definitions are reported separately:
  junction-only : the junction occurs in the index under ANY V-family; K is the
                  union of donors over those V-families (valid because the index
                  stores the donor list per row).
  junction+Vfam : the (V-family, junction) key itself occurs in the index.

Anything not in the index is NA, not zero: the index retains only chains seen in
>= 2 donors, so absence conflates "0 donors" and "1 donor".
"""
import collections
import sys


def load_queries(path):
    junctions = set()
    keyed = set()
    with open(path, encoding="utf-8") as fh:
        header = fh.readline()
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            j, fam = parts[0], parts[2]
            junctions.add(j)
            if fam:
                keyed.add((fam, j))
    return junctions, keyed


def main():
    if len(sys.argv) != 4:
        print(__doc__)
        return 2
    qpath, mpath, outpath = sys.argv[1:4]
    junctions, keyed = load_queries(qpath)
    print(f"query unique junctions: {len(junctions):,}")
    print(f"query (V-family, junction) keys with a V call: {len(keyed):,}")

    # junction -> {vfam: (K, donor set)}
    found = collections.defaultdict(dict)
    n_rows = 0
    N = None
    with open(mpath, encoding="utf-8") as fh:
        for line in fh:
            p = line.split()
            if len(p) < 7 or p[0] != "tcr:":
                continue
            n_rows += 1
            fam, _, cdr3 = p[1].partition(",")
            if cdr3 not in junctions:
                continue
            k = int(p[3])
            N = int(p[5])
            donors = frozenset(p[7:])
            if len(donors) != k:
                print(f"  !! K mismatch for {p[1]}: header {k} vs {len(donors)} donor ids")
            found[cdr3][fam] = (k, donors)
    print(f"index rows scanned: {n_rows:,}   N(donors) = {N}")

    hit_j = set(found)
    hit_keyed = {(fam, j) for j, d in found.items() for fam in d}

    print()
    print("=== coverage ===")
    print(f"junction-only : {len(hit_j):,} / {len(junctions):,} = {len(hit_j)/len(junctions):.2%}")
    inter = hit_keyed & keyed
    print(f"junction+Vfam : {len(inter):,} / {len(keyed):,} = {len(inter)/len(keyed):.2%}")

    # K distribution of the junction-only hits (union over V-families)
    union_k = {}
    for j, fams in found.items():
        u = set()
        for _fam, (_k, donors) in fams.items():
            u |= donors
        union_k[j] = len(u)
    hist = collections.Counter(union_k.values())
    print()
    print("=== union K for junction-only hits ===")
    for k in sorted(hist)[:15]:
        print(f"  K={k:<4} {hist[k]:>6,}")
    if union_k:
        vals = sorted(union_k.values())
        print(f"  min={vals[0]} median={vals[len(vals)//2]} max={vals[-1]}")
        for thr in (2, 3, 5, 10, 20, 50):
            c = sum(1 for v in vals if v >= thr)
            print(f"  union K>={thr:<3} {c:>6,}  ({c/len(junctions):.2%} of all queries)")

    with open(outpath, "w", encoding="utf-8", newline="") as oh:
        oh.write("junction_aa\tv_families\tper_family_K\tunion_K\tn_donors_total\n")
        for j in sorted(found):
            fams = found[j]
            oh.write("\t".join([
                j,
                ",".join(sorted(fams)),
                ",".join(f"{f}:{fams[f][0]}" for f in sorted(fams)),
                str(union_k[j]),
                str(N),
            ]) + "\n")
    print(f"\nwrote {outpath}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
