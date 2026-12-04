"""Build the cancer-related TRB junction query set from the IEDB receptor export.

Usage:
    python -I tools/build_query_set.py <tcr_full_v3.csv> <out.tsv>

Cancer-related is defined explicitly below (conservative, pre-registered):
tumour antigens with established TAA status, plus oncoviruses whose antigens are
the transforming proteins. Human self-antigens of autoimmune disease
(insulin, orexin, GAD, MBP, collagen, vimentin, ...) are deliberately excluded.

Output columns: junction_aa, v_gene_raw, v_family, antigen, organism, assay_type,
mhc, receptor_id, epitope.
"""
import csv
import re
import sys

# --- pre-registered cancer-related definition -------------------------------
TUMOUR_MOLECULES = {
    "Wilms tumor protein",                            # WT1
    "Melanoma antigen recognized by T-cells 1",       # MART-1 / MLANA
    "Cancer/testis antigen 1",                        # NY-ESO-1
    "Melanocyte protein PMEL",                        # gp100
    "Chain C, Melanocyte protein PMEL",
    "Melanoma-associated antigen 3",                  # MAGE-A3
    "Melanoma-associated antigen 10",                 # MAGE-A10
    "Kinetochore protein Nuf2",                       # NUF2 / CDCA1
    "Lymphocyte antigen 6K",                          # LY6K
}
ONCOVIRUS_ORGANISM_SUBSTRINGS = (
    "papilloma",            # HPV 16/18 E6/E7
    "merkel cell polyoma",  # MCPyV
    "t-cell leukemia virus",  # HTLV-1
    "t cell leukemia virus",
)

# IEDB mixes IMGT ("TRBV7-9*01") and Adaptive ("TCRBV6-5*01") nomenclature.
VFAM_RE = re.compile(r"T(?:C)?RBV(\d+)")


def v_family(raw):
    """Map an IMGT TRBV call to the pubtcrs V-family label (V01..V30).

    Returns (label, status) where status is 'ok', 'ambiguous', 'unparsed' or 'missing'.
    """
    if not raw or not raw.strip():
        return None, "missing"
    hits = {m.group(1) for m in VFAM_RE.finditer(raw)}
    if not hits:
        return None, "unparsed"
    fams = {f"V{int(h):02d}" for h in hits}
    if len(fams) > 1:
        return None, "ambiguous"
    return fams.pop(), "ok"


def is_cancer_related(organism, molecule):
    if molecule in TUMOUR_MOLECULES:
        return True
    low = organism.lower()
    return any(s in low for s in ONCOVIRUS_ORGANISM_SUBSTRINGS)


AA = set("ACDEFGHIKLMNPQRSTVWY")


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        return 2
    src, out = sys.argv[1], sys.argv[2]
    csv.field_size_limit(1 << 24)

    stats = {
        "rows": 0, "cancer_rows": 0, "beta_present": 0,
        "junction_missing": 0, "junction_bad_aa": 0, "emitted": 0,
    }
    vstat = {"ok": 0, "ambiguous": 0, "unparsed": 0, "missing": 0}
    seen = set()

    with open(src, encoding="utf-8", errors="replace", newline="") as fh, \
         open(out, "w", encoding="utf-8", newline="") as oh:
        r = csv.reader(fh)
        next(r), next(r)
        w = csv.writer(oh, delimiter="\t", lineterminator="\n")
        w.writerow(["junction_aa", "v_gene_raw", "v_family", "antigen",
                    "organism", "assay_type", "mhc", "receptor_id", "epitope"])
        for row in r:
            stats["rows"] += 1
            organism, molecule = row[8], row[7]
            if not is_cancer_related(organism, molecule):
                continue
            stats["cancer_rows"] += 1
            # beta chain can sit in chain 1 or chain 2
            for base in (12, 43):
                if row[base].strip().lower() != "beta":
                    continue
                stats["beta_present"] += 1
                junction = row[base + 13].strip().upper()   # 'Junction Calculated'
                vraw = (row[base + 3].strip() or row[base + 4].strip())  # curated else calculated V
                if not junction:
                    stats["junction_missing"] += 1
                    continue
                if not junction or set(junction) - AA:
                    stats["junction_bad_aa"] += 1
                    continue
                fam, status = v_family(vraw)
                vstat[status] += 1
                key = (junction, fam or "")
                if key in seen:
                    continue
                seen.add(key)
                stats["emitted"] += 1
                w.writerow([junction, vraw, fam or "", molecule, organism,
                            row[9], row[11], row[1], row[6]])

    for k, v in stats.items():
        print(f"{k}: {v:,}")
    print("V-family mapping:", {k: f"{v:,}" for k, v in vstat.items()})
    tot = sum(vstat.values())
    if tot:
        print(f"V-family mapping success: {vstat['ok']/tot:.2%}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
