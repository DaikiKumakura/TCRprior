"""Measure how often an independent TIL-derived candidate chain matches a
curated non-tumour antigen record in IEDB.

This is the pre-registered go/no-go for the curated-antigen-evidence leg
(MEMO M2 second half). Nothing here is implemented in the package yet; this
script only measures whether the leg would ever fire.

PRE-REGISTERED BEFORE RUNNING (grill Q12-Q14, docs/feasibility.md):

  Denominator   The 67 Scheper et al. 2019 chains that were functionally
                tested and found NON-reactive to autologous tumour. These are
                the chains a deprioritization screen is supposed to flag.
                Labels come from experimental reactivity, not from database
                matching, so they are independent of IEDB. Using the existing
                3,311-chain query set would be circular: it was built FROM
                IEDB and would match by construction.

  Numerator     Chains with at least one exact CDR3-beta junction match to an
                IEDB receptor record whose epitope source is NON-TUMOUR.

  Granularity   Junction only (exact amino-acid junction). A no-go floor test
                must use the most permissive definition, otherwise a zero
                would be an artefact of a strictness we did not have to
                adopt. Junction + V-family is reported descriptively.

  Gate          0 of 67  -> NO-GO. Report the one-sided 95% upper bound
                            1 - 0.05^(1/67) = 4.4%.
                >= 1     -> nonzero; implement as EXPERIMENTAL only.
                            Promotion to a core feature is deferred to a
                            larger independent set, because n = 67 cannot
                            distinguish useful rates from marginal ones
                            (2/67 = 3.0%, 95% CI roughly 0.4-10.4%).

  Non-tumour    Source Organism is neither human nor an oncovirus. An
                HPV-specific TCR in a tumour is tumour-reactive, not a
                bystander, so oncoviruses count as tumour-associated. The
                oncovirus list is the one pre-registered in
                tools/build_query_set.py and is not extended here.

Also reported, descriptively and NOT part of the gate: any-record match rate,
tumour-antigen matches, and the 6 functionally reactive chains (which should
not be flagged; n = 6 has no power to establish that, and we do not pretend
otherwise).

Usage:
  python -I tools/measure_curated_hits.py <scheper_labels.tsv> <iedb_csv>
"""

import csv
import math
import re
import sys
from collections import defaultdict

# Pre-registered: identical to tools/build_query_set.py, not extended here.
ONCOVIRUS_ORGANISM_SUBSTRINGS = (
    "papilloma", "merkel cell polyoma", "t-cell leukemia virus",
    "t cell leukemia virus",
)
# IEDB mixes IMGT ("TRBV7-9*01") and Adaptive ("TCRBV6-5*01") nomenclature.
VFAM_RE = re.compile(r"T(?:C)?RBV(\d+)")

CH1, CH2 = 12, 43
OFF_TYPE, OFF_VCUR, OFF_VCALC, OFF_JUNC = 0, 3, 4, 13
COL_RECEPTOR_ID = 1
COL_EPITOPE_NAME = 6
COL_SOURCE_MOLECULE = 7
COL_SOURCE_ORGANISM = 8
COL_MHC = 11


def v_family(v_call):
    """V-family labels present in a call, as a set. Never guesses."""
    if not v_call:
        return set()
    return {"V%02d" % int(m) for m in VFAM_RE.findall(v_call)}


def classify_organism(organism, molecule):
    """non_tumour / tumour / unknown. Pre-registered rule."""
    o = (organism or "").strip().lower()
    if not o:
        return "unknown"
    if "homo sapiens" in o:
        return "tumour"          # a human self/tumour antigen
    if any(s in o for s in ONCOVIRUS_ORGANISM_SUBSTRINGS):
        return "tumour"          # oncoviral antigen in a tumour is on-target
    return "non_tumour"


def load_queries(path):
    rows = []
    with open(path, newline="", encoding="utf-8") as fh:
        for rec in csv.DictReader(fh, delimiter="\t"):
            rows.append(rec)
    return rows


def main(scheper_path, iedb_path):
    out = sys.stdout

    queries = load_queries(scheper_path)
    tested = [q for q in queries if q.get("tested", "").strip() == "yes"]
    non_reactive = [q for q in tested if q["label"] == "non_reactive"]
    reactive = [q for q in tested if q["label"] == "reactive"]

    out.write("query set: %s\n" % scheper_path)
    out.write("  rows total            %d\n" % len(queries))
    out.write("  functionally tested   %d\n" % len(tested))
    out.write("  non_reactive (gate)   %d\n" % len(non_reactive))
    out.write("  reactive (descriptive) %d\n" % len(reactive))

    # The gate denominator must be exactly the pre-registered 67. If the
    # labelled file has changed, stop rather than silently gating on a
    # different denominator than the one registered.
    if len(non_reactive) != 67:
        out.write("\nREFUSING TO GATE: pre-registered denominator is 67 "
                  "non-reactive chains, found %d. Re-register before "
                  "measuring.\n" % len(non_reactive))
        return 2

    wanted = {}
    for q in non_reactive + reactive:
        j = q["junction_aa"].strip().upper()
        if j:
            wanted.setdefault(j, []).append(q)
    out.write("  distinct junctions    %d\n\n" % len(wanted))

    # Single streaming pass over IEDB. Only beta chains are considered; a
    # candidate beta junction matching an IEDB ALPHA junction would be
    # meaningless.
    hits = defaultdict(list)
    n_records = n_beta = 0
    with open(iedb_path, newline="", encoding="utf-8", errors="replace") as fh:
        r = csv.reader(fh)
        next(r)
        next(r)
        for row in r:
            n_records += 1
            for base in (CH1, CH2):
                ctype = (row[base + OFF_TYPE] or "").strip().lower()
                if "beta" not in ctype:
                    continue
                n_beta += 1
                junc = (row[base + OFF_JUNC] or "").strip().upper()
                if not junc or junc not in wanted:
                    continue
                v_call = (row[base + OFF_VCUR] or "").strip() or \
                         (row[base + OFF_VCALC] or "").strip()
                organism = row[COL_SOURCE_ORGANISM]
                molecule = row[COL_SOURCE_MOLECULE]
                hits[junc].append({
                    "receptor_id": row[COL_RECEPTOR_ID],
                    "epitope": row[COL_EPITOPE_NAME],
                    "molecule": molecule,
                    "organism": organism,
                    "mhc": row[COL_MHC],
                    "v_call": v_call,
                    "v_families": v_family(v_call),
                    "klass": classify_organism(organism, molecule),
                })

    out.write("IEDB: %s\n" % iedb_path)
    out.write("  records scanned       %d\n" % n_records)
    out.write("  beta chains seen      %d\n" % n_beta)
    out.write("  query junctions with at least one beta record: %d\n\n"
              % len(hits))

    def tally(group, name):
        any_hit = nt_hit = tu_hit = nt_vfam = 0
        detail = []
        for q in group:
            j = q["junction_aa"].strip().upper()
            recs = hits.get(j, [])
            if not recs:
                continue
            any_hit += 1
            nt = [h for h in recs if h["klass"] == "non_tumour"]
            tu = [h for h in recs if h["klass"] == "tumour"]
            if nt:
                nt_hit += 1
                qfam = v_family(q.get("v_gene_raw", ""))
                if qfam and any(h["v_families"] & qfam for h in nt):
                    nt_vfam += 1
            if tu:
                tu_hit += 1
            detail.append((q, recs))
        out.write("--- %s (n = %d) ---\n" % (name, len(group)))
        out.write("  any curated beta record      %d\n" % any_hit)
        out.write("  NON-TUMOUR antigen record    %d   <- gate quantity\n"
                  % nt_hit)
        out.write("    also matching V-family     %d\n" % nt_vfam)
        out.write("  tumour/self antigen record   %d\n" % tu_hit)
        return nt_hit, detail

    nt_hit, detail = tally(non_reactive, "non_reactive chains")
    out.write("\n")
    r_nt, r_detail = tally(reactive, "reactive chains (should NOT be flagged)")

    for name, det in (("non_reactive", detail), ("reactive", r_detail)):
        if det:
            out.write("\nmatched %s chains in detail:\n" % name)
            for q, recs in det:
                out.write("  %s  %s  (%s)\n"
                          % (q["tcr_id"], q["junction_aa"], q["v_gene_raw"]))
                seen = set()
                for h in recs:
                    key = (h["organism"], h["molecule"], h["epitope"])
                    if key in seen:
                        continue
                    seen.add(key)
                    out.write("      [%s] %s | %s | epitope %s | %s\n"
                              % (h["klass"], h["organism"] or "(blank)",
                                 h["molecule"] or "(blank)",
                                 h["epitope"] or "(blank)",
                                 h["v_call"] or "(no V)"))

    # ---------------------------------------------------------- the verdict
    n = len(non_reactive)
    out.write("\n" + "=" * 68 + "\n")
    out.write("PRE-REGISTERED GATE (grill Q13 = non-tumour only, Q14 = binary)\n")
    out.write("  non-tumour curated matches: %d of %d\n" % (nt_hit, n))
    if nt_hit == 0:
        upper = -math.expm1(math.log(0.05) / n)
        out.write("  one-sided 95%% upper bound : %.4f (%.2f%%)\n"
                  % (upper, 100 * upper))
        out.write("  VERDICT: NO-GO. The curated-evidence leg would fire on "
                  "at most about 1 in %d candidates of this kind.\n"
                  % round(1 / upper))
    else:
        rate = nt_hit / n
        lo = 0.0 if nt_hit == 0 else None
        out.write("  observed rate             : %.4f (%.2f%%)\n"
                  % (rate, 100 * rate))
        out.write("  VERDICT: nonzero. Implement as EXPERIMENTAL only; "
                  "promotion deferred to a larger independent set "
                  "(n = %d cannot distinguish useful from marginal rates).\n"
                  % n)
    out.write("=" * 68 + "\n")
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.stderr.write(__doc__)
        sys.exit(1)
    sys.exit(main(sys.argv[1], sys.argv[2]))
