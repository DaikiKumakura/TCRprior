"""Build the labelled TRB set from Scheper et al. 2019 Supplementary Table 4.

Usage:
    python -I tools/build_scheper_labels.py <m6.xlsx> <out.tsv>

Labels come from the paper's own text, not from any database:
tumour reactivity was measured as CD137 induction on donor T cells transduced
with each TCR and co-cultured with autologous tumour. Per the Supplementary
Information, the reactive TCRs among the sequenced patients are OVC21-17 and
CRC11-1, -5, -7, -8, -9a; the reactive fractions reported are 0.05 (OVC21),
0 (OVC48), 0.31 (CRC11) and 0 (CRC15). Only rows marked "Functionally tested"
carry a label; untested rows are emitted with label "unknown".

Output: tcr_id, patient, label, junction_aa, v_gene_raw, v_family, tested
"""
import re
import sys

import openpyxl

REACTIVE = {"OVC21-17", "CRC11-1", "CRC11-5", "CRC11-7", "CRC11-8", "CRC11-9a"}
VFAM_RE = re.compile(r"T(?:C)?RBV(\d+)")
AA = set("ACDEFGHIKLMNPQRSTVWY")


def v_family(raw):
    if not raw:
        return None, "missing"
    fams = {f"V{int(m.group(1)):02d}" for m in VFAM_RE.finditer(str(raw))}
    if not fams:
        return None, "unparsed"
    if len(fams) > 1:
        return None, "ambiguous"
    return fams.pop(), "ok"


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        return 2
    src, out = sys.argv[1], sys.argv[2]
    wb = openpyxl.load_workbook(src, read_only=True, data_only=True)
    rows_out = []
    vstat = {"ok": 0, "ambiguous": 0, "unparsed": 0, "missing": 0}
    for name in [s for s in wb.sheetnames if s.endswith("_single_cells")]:
        patient = name.split("_")[0]
        ws = wb[name]
        rows = list(ws.iter_rows(values_only=True))
        hdr = next((i for i, r in enumerate(rows) if r and r[0] == "Sample id"), None)
        if hdr is None:
            print(f"  !! no header in {name}")
            continue
        for r in rows[hdr + 1:]:
            if not r or not any(r):
                continue
            tested = (str(r[1]).strip().lower() == "yes") if r[1] else False
            tcr_id = (str(r[2]).strip() if r[2] else "")
            junction = (str(r[8]).strip().upper() if r[8] else "")
            vraw = (str(r[9]).strip() if r[9] else "")
            if not junction or set(junction) - AA:
                continue
            fam, status = v_family(vraw)
            vstat[status] += 1
            if not tested:
                label = "unknown"
            elif tcr_id in REACTIVE:
                label = "reactive"
            else:
                label = "non_reactive"
            rows_out.append((tcr_id, patient, label, junction, vraw, fam or "",
                             "yes" if tested else "no"))

    with open(out, "w", encoding="utf-8", newline="") as oh:
        oh.write("tcr_id\tpatient\tlabel\tjunction_aa\tv_gene_raw\tv_family\ttested\n")
        for row in rows_out:
            oh.write("\t".join(row) + "\n")

    from collections import Counter
    c = Counter(r[2] for r in rows_out)
    print(f"rows written: {len(rows_out)}")
    print("labels:", dict(c))
    print("per patient:", dict(Counter((r[1], r[2]) for r in rows_out)))
    print("V-family mapping:", vstat)
    # sanity check against the paper's reported fractions
    for pt, frac in (("OVC21", 0.05), ("OVC48", 0.0), ("CRC11", 0.31), ("CRC15", 0.0)):
        tested = [r for r in rows_out if r[1] == pt and r[6] == "yes"]
        react = [r for r in tested if r[2] == "reactive"]
        if tested:
            obs = len(react) / len(tested)
            print(f"  {pt}: reactive {len(react)}/{len(tested)} = {obs:.2f}  (paper: {frac})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
