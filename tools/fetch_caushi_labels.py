"""Rebuild an experimentally labelled TCRbeta set from Caushi et al. 2021.

WHY THIS SCRIPT EXISTS

The specificity of this package's population flag is unestablished, and
docs/feasibility.md section 14 shows why no reanalysis of the Scheper set can
settle it: 6 reactive chains give power 0.108. Section 23 records the search
for an adequately powered, non-circular alternative. This is the one source
found that supplies both labels and sequences.

    Caushi JX et al. Transcriptional programs of neoantigen-specific TIL in
    anti-PD-1-treated lung cancers. Nature 2021;596:126-132.
    doi:10.1038/s41586-021-03752-4 (open access; PMC8338555)
    Supplementary Table 8, in Supplementary Data file MOESM8.

WHY THE LABELS ARE USABLE

Labels come from the MANAFEST and viraFEST functional assays run by the
original authors, not from matching CDR3 sequences against a database. That
matters because this package's flag IS a database/cohort lookup, so a
database-derived label would make any evaluation circular (section 12).

    MANA   = mutation-associated neoantigen specific = tumour-reactive
    Viral  = influenza / CMV / EBV specific = experimentally confirmed
             NON-tumour-reactive, i.e. a bystander with a known cause

The table carries a separate "Antigen specificity matched to VDJdb" column.
It is preserved here as `vdjdb` so that any analysis can show it was not used
to assign a label; it is populated for only a small minority of rows.

WHAT THIS SET CANNOT SETTLE, STATED HERE SO IT TRAVELS WITH THE DATA

  * The negative class is VIRUS-specific, not "bystander in general". A result
    would speak to virus-specific bystanders only, and says nothing about
    bystanders of unknown specificity.
  * Influenza-specific TCRs are known to be shared across individuals. A high
    flag rate on them is partly expected from publicness alone. That is the
    product's own mechanism rather than an artefact, but it means such a test
    measures whether the screen separates virus-specific from neoantigen-
    specific chains, not whether publicness is causally about reactivity.
  * All patients are lung cancer, where the Scheper set was ovarian and
    colorectal. Neither is a sample of anything wider.
  * NO sequence carries both a reactive and a non-reactive label, which would
    have been a real problem. Six sequences do appear twice, each time under
    two different VIRAL annotations ("Viral (Influenza)" and "Viral (CMV, EBV,
    Influenza A)"), so they agree on the binary label. That makes 157 rows but
    151 unique sequences: 72 reactive and 79 unique non-reactive. Whether to
    count rows or unique sequences is a choice an analysis must state.

This script downloads nothing but that one public supplementary file, writes
one TSV, and asserts nothing about the flag.

Usage:
    python -I tools/fetch_caushi_labels.py <output_dir>
"""

import collections
import io
import os
import re
import sys
import urllib.request

URL = ("https://static-content.springer.com/esm/"
       "art%3A10.1038%2Fs41586-021-03752-4/MediaObjects/"
       "41586_2021_3752_MOESM8_ESM.xlsx")
SHEET = "Supplementary Table 8"
CDR3 = re.compile(r"^C[ACDEFGHIKLMNPQRSTVWY]{6,26}[FW]$")
# Counts as published, so a changed file is caught rather than absorbed.
EXPECTED_MANA = 72
EXPECTED_VIRAL = 85


def main(argv):
    if len(argv) < 2:
        sys.exit("usage: python -I tools/fetch_caushi_labels.py <output_dir>")
    out_dir = argv[1]
    os.makedirs(out_dir, exist_ok=True)

    try:
        from openpyxl import load_workbook
    except ImportError:
        sys.exit("openpyxl is required: pip install openpyxl")

    xlsx = os.path.join(out_dir, "41586_2021_3752_MOESM8_ESM.xlsx")
    if not os.path.exists(xlsx):
        req = urllib.request.Request(
            URL, headers={"User-Agent": "research-client"})
        with urllib.request.urlopen(req, timeout=180) as r, \
                open(xlsx, "wb") as f:
            f.write(r.read())
        print("downloaded %d bytes" % os.path.getsize(xlsx))
    else:
        print("using cached %s" % xlsx)

    wb = load_workbook(xlsx, read_only=True, data_only=True)
    if SHEET not in wb.sheetnames:
        sys.exit("sheet %r is gone; the file changed. Do not guess a "
                 "replacement." % SHEET)
    rows = [["" if v is None else str(v).strip() for v in r]
            for r in wb[SHEET].iter_rows(values_only=True)]

    # Resolve columns by name. A silently wrong column would yield a label set
    # that looks real; the same reasoning as data-raw/ingest_iedb.R.
    hdr_i = next(i for i, r in enumerate(rows) if "Patient" in r)
    hdr = rows[hdr_i]

    def col(name):
        idx = [i for i, h in enumerate(hdr) if h == name]
        if len(idx) != 1:
            sys.exit("expected exactly one %r column, found %d"
                     % (name, len(idx)))
        return idx[0]

    i_pat = col("Patient")
    i_seq = col("TCR clonotype (AA)")
    i_lab = col("Type of antigen recognized (viral or MANA)")
    i_ag = col("Antigen recognized (protein)")
    i_vdj = col("Antigen specificity matched to VDJdb")

    recs, dropped = [], 0
    for r in rows[hdr_i + 1:]:
        if len(r) <= max(i_lab, i_vdj):
            continue
        # Published table footnotes sequences with trailing asterisks.
        seq = re.sub(r"\*+$", "", r[i_seq]).strip().upper()
        if not seq:
            continue
        if not CDR3.match(seq):
            dropped += 1
            continue
        lab = r[i_lab].strip()
        recs.append({
            "patient": r[i_pat],
            "junction_aa": seq,
            "label": "reactive" if lab.upper() == "MANA" else "non_reactive",
            "assay_label": lab,
            "antigen": r[i_ag],
            "vdjdb": r[i_vdj],
        })
    if dropped:
        print("skipped %d row(s) whose clonotype is not a usable junction"
              % dropped)

    n_react = sum(1 for x in recs if x["label"] == "reactive")
    n_non = len(recs) - n_react
    print("reactive (MANA): %d   non-reactive (viral): %d" % (n_react, n_non))
    print("assay labels:", dict(collections.Counter(
        x["assay_label"] for x in recs)))
    print("patients:", len(set(x["patient"] for x in recs)))
    print("rows with a VDJdb annotation (not used for labelling): %d"
          % sum(1 for x in recs if x["vdjdb"] not in ("NA", "", "nan")))

    by_seq = collections.defaultdict(set)
    for x in recs:
        by_seq[x["junction_aa"]].add(x["label"])
    both = sorted(s for s, v in by_seq.items() if len(v) > 1)
    print("sequences carrying BOTH reactive and non-reactive labels (%d): %s"
          % (len(both), ", ".join(both) if both else "none"))
    if both:
        print("  CONFLICT: reported, not resolved. An analysis must decide and "
              "say what it did.")
    dup = [s for s, c in collections.Counter(
        x["junction_aa"] for x in recs).items() if c > 1]
    print("unique sequences: %d (%d reactive, %d non-reactive); %d sequence(s) "
          "appear on more than one row" % (
              len(by_seq),
              len({x["junction_aa"] for x in recs if x["label"] == "reactive"}),
              len({x["junction_aa"] for x in recs
                   if x["label"] == "non_reactive"}),
              len(dup)))
    print("  row counts and unique-sequence counts therefore differ; an "
          "analysis must state which it used.")

    if (n_react, n_non) != (EXPECTED_MANA, EXPECTED_VIRAL):
        print("WARNING: counts differ from the published %d/%d. The file or "
              "this parser changed; do not use the output until the "
              "difference is understood."
              % (EXPECTED_MANA, EXPECTED_VIRAL))

    out = os.path.join(out_dir, "caushi_labels.tsv")
    cols = ["patient", "junction_aa", "label", "assay_label", "antigen",
            "vdjdb"]
    with io.open(out, "w", encoding="utf-8", newline="\n") as f:
        f.write("\t".join(cols) + "\n")
        for x in recs:
            f.write("\t".join(str(x[c]) for c in cols) + "\n")
    print("written: %s (%d records)" % (out, len(recs)))
    print("Local use only. Not redistributed by this project; refdata/ is "
          "gitignored.")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
