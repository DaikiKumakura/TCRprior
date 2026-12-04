# Measure population-reference coverage on an INDEPENDENT candidate set.
#
# Resolves docs/feasibility.md §8 item 3 ("Unbiased coverage on independent
# TIL/scV(D)J input"). Run through the package's own query path, not a
# standalone reimplementation, because the quantity of interest is what the
# package actually answers for a user.
#
# ============================ PRE-REGISTRATION ============================
# Fixed 2026-12-04 BEFORE the measurement was run. Recorded here so it travels
# with the code and cannot be rewritten after seeing the number.
#
# QUERY SET
#   All unique junctions in refdata/scheper_labels.tsv: TIL-derived TCRbeta
#   chains from Scheper et al. Nat Med 2019 (ovarian and colorectal).
#   122 rows, 119 unique junctions. Reactivity-tested (73) and untested (49)
#   chains are BOTH included, because a user's candidate list is not
#   pre-filtered by reactivity testing. Labels are not used at all here:
#   coverage is label-independent.
#
#   "Independent" means independent of the reference's construction and of
#   IEDB. It does NOT mean a random sample of anything: two tumour types,
#   n = 119. The 45.14% figure in §15 came from an IEDB-derived set and is a
#   favourable upper bound, not a comparator.
#
# MEASURES
#   primary   junction identity. The DeWitt cohort is indexed at v_family, so
#             a junction-only query takes the exact union of donor sets across
#             V-families. Covered = status "observed". Not covered =
#             "not_in_index".
#   secondary junction + V-family identity.
#   Clopper-Pearson two-sided 95% intervals on both.
#
# GATE  (Q16 = floor only; Q17 = 50%)
#   There is NO promotion threshold. Coverage is necessary but not sufficient:
#   the blocking unknown is whether the flag is SPECIFIC (§14), and a coverage
#   number may never promote an unvalidated claim. [Corrected after this
#   registration was fixed: the Fisher p quoted here was 0.406, which was
#   wrong; it is 0.657 at power 0.108. The registered criterion is the 50%
#   floor below and is unaffected - only a quoted figure changed. See
#   tools/specificity_power.R.]
#
#   DISQUALIFYING FLOOR: primary coverage < 50% of the 119 chains.
#   The floor is grounded in claims accuracy, not utility. README says the
#   package "tells you how many reference donors the exact chain was detected
#   in". If it cannot answer for most chains, every individual row is still
#   honest but that sentence is not. Below the floor, the README's primary
#   claim is rewritten to say it answers a minority of chains, and
#   not_in_index is presented as the default response rather than an edge case.
#
#   Passing the floor promises NOTHING. It does not leave developer preview;
#   MEMO revision 0.2 item 5 additionally requires specificity to be
#   established, which it is not.
#
#   Failing the floor does not make the package wrong. The per-row 0-vs-NA
#   discipline is unaffected. Only the advertised description changes.
# ==========================================================================
#
# Usage: Rscript tools/measure_coverage.R [reference_dir] [labels_tsv]

args <- commandArgs(trailingOnly = TRUE)
ref_dir <- if (length(args) >= 1L) args[[1]] else "refdata/dewitt_reference"
lab_path <- if (length(args) >= 2L) args[[2]] else "refdata/scheper_labels.tsv"

FLOOR <- 0.50
N_EXPECTED <- 119L

suppressMessages({
  if (requireNamespace("pkgload", quietly = TRUE) &&
      file.exists("DESCRIPTION")) pkgload::load_all(".", quiet = TRUE) else
        library(TCRprior)
})

lab <- read.delim(lab_path, stringsAsFactors = FALSE)
j <- unique(toupper(trimws(lab$junction_aa)))
j <- j[nzchar(j)]
cat("rows in label file:", nrow(lab), " unique junctions:", length(j), "\n")
if (length(j) != N_EXPECTED) {
  cat("REFUSING TO GATE: the pre-registered query set is", N_EXPECTED,
      "unique junctions, this file yields", length(j),
      ".\nThe set changed after registration; re-register before gating.\n")
  quit(status = 2L)
}

# One V call per unique junction, for the secondary measure. Where the same
# junction appears with several V genes, take the first: the secondary measure
# is reported as indicative, and the primary measure ignores V entirely.
vmap <- lab[!duplicated(toupper(trimws(lab$junction_aa))), ]
vmap <- vmap[match(j, toupper(trimws(vmap$junction_aa))), ]

ref <- load_reference(ref_dir)
on.exit(close_reference(ref), add = TRUE)
coh <- ref$cohorts$cohort_id[[1]]
cat("reference:", ref_dir, " cohort:", coh,
    " identity_level:", ref$cohorts$identity_level[[1]],
    " coverage_mode:", ref$cohorts$coverage_mode[[1]],
    " donors:", ref$cohorts$n_donors[[1]], "\n\n")

# -------------------------------------------------- positive control first
# An absence is indistinguishable from a broken query path, so establish that
# the path finds something before counting anything that it does not find.
ctl_present <- "CASSLGQETQYF"
ctl_absent <- "CASSWWWWWWWWWWWWWWWF"
probe <- assess_tcr(validate_tcr(data.frame(
  junction_aa = c(ctl_present, ctl_absent), chain = "TRB",
  stringsAsFactors = FALSE)), ref, cohorts = coh)
ps <- probe$summary
print(ps[, c("junction_aa", "population_status", "n_detected",
             "n_eligible")])
if (!any(ps$population_status == "observed")) {
  stop("positive control was not found in the reference. The query path is ",
       "broken; do not trust any absence it reports.", call. = FALSE)
}
if (!any(ps$population_status == "not_in_index")) {
  stop("the deliberately absent control was not reported as not_in_index. ",
       "Absence semantics are broken.", call. = FALSE)
}
cat("control: one present chain observed, one absent chain not_in_index.\n\n")

# identity is an EXPLICIT argument: supplying a v_gene column does not change
# the matching level (MEMO section 287 forbids a silent switch). Passing it is
# therefore mandatory for the secondary measure. A first version of this script
# omitted it and measured the primary quantity twice, reporting two identical
# figures as if they were two measures.
measure <- function(x, what, identity = "junction") {
  s <- assess_tcr(validate_tcr(x), ref, cohorts = coh,
                  identity = identity)$summary
  tb <- table(s$population_status)
  cat("--- ", what, " ---\n", sep = "")
  print(tb)
  n <- nrow(s)
  k <- sum(s$population_status == "observed")
  ci <- clopper_pearson(k, n, conf_level = 0.95)
  cat(sprintf("covered %d/%d = %.2f%%  (95%% CI %.2f%%-%.2f%%)\n\n",
              k, n, 100 * k / n, 100 * ci[[1]], 100 * ci[[2]]))
  list(k = k, n = n, p = k / n, ci = ci, status = s)
}

prim <- measure(data.frame(junction_aa = j, chain = "TRB",
                           stringsAsFactors = FALSE),
                "PRIMARY: junction identity (V-family union)")
sec <- measure(data.frame(junction_aa = j, chain = "TRB",
                          v_gene = vmap$v_gene_raw, stringsAsFactors = FALSE),
               "SECONDARY: junction + V-family identity",
               identity = "v_family")
if (sec$k == prim$k) {
  cat("WARNING: the two measures agree exactly. Check that identity was ",
      "actually applied before believing this.

", sep = "")
}

# K distribution among the covered chains: a coverage number says nothing
# about whether the detections are near the censoring boundary.
obs <- prim$status[prim$status$population_status == "observed", ]
cat("K among covered chains: min", min(obs$n_detected),
    " median", stats::median(obs$n_detected),
    " max", max(obs$n_detected),
    " at K=2:", sum(obs$n_detected == 2L),
    " at K>=10:", sum(obs$n_detected >= 10L), "\n\n")

cat("=========================== GATE ===========================\n")
cat(sprintf("pre-registered disqualifying floor: primary coverage >= %.0f%%\n",
            100 * FLOOR))
cat(sprintf("observed: %.2f%% (95%% CI %.2f%%-%.2f%%)\n",
            100 * prim$p, 100 * prim$ci[[1]], 100 * prim$ci[[2]]))
if (prim$p < FLOOR) {
  cat("RESULT: FLOOR NOT MET. The README's primary claim must be rewritten\n",
      "to say the package answers a minority of candidate chains, and\n",
      "not_in_index presented as the default response.\n", sep = "")
} else {
  cat("RESULT: floor met. This promises nothing: it does not leave developer\n",
      "preview, because specificity remains unestablished (Fisher p = 0.657\n",
      "at power 0.108: uninformative, not negative).\n",
      sep = "")
}
if (prim$ci[[1]] < FLOOR && prim$ci[[2]] > FLOOR) {
  cat("NOTE: the 95% interval straddles the floor, so n = 119 does not\n",
      "settle the question in either direction. The point estimate decides\n",
      "the pre-registered call; the interval says how little that call is\n",
      "worth as evidence about coverage beyond these 119 chains.\n", sep = "")
}
cat("============================================================\n")
