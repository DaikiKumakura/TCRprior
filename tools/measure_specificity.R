# Measure whether the population flag separates assay-confirmed VIRUS-SPECIFIC
# from assay-confirmed NEOANTIGEN-SPECIFIC CDR3beta chains (Caushi et al. 2021).
#
# Addresses docs/feasibility.md section 24 and MEMO revision 0.6 item 1(b).
#
# ===================== PROVENANCE OF THIS FILE: READ FIRST =====================
# This script is a RECONSTRUCTION, written 2026-12-11, of a measurement that
# section 24 reports as already run on 2026-12-10. It is NOT the original.
#
# The original is unrecoverable as written:
#   * the protocol file section 24 cites by SHA-256 is not in the repository, and
#   * the digest it quotes is 63 hex characters, so it cannot identify any file
#     even if that file reappeared. A SHA-256 is 64.
#
# Therefore this script CANNOT be treated as reproducing the original protocol.
# What it does is state a protocol explicitly, in code, and compute the result.
# Where section 24 under-specifies a choice, the choice is marked RECONSTRUCTED
# below and is made on grounds that do not depend on the outcome. A figure here
# that agrees with section 24 is corroboration; a figure that disagrees means
# section 24's number has no surviving derivation and must be withdrawn rather
# than reconciled by adjusting this file.
#
# Do not tune anything in this file to make it match section 24.
#
# OUTCOME OF THE FIRST RUN (2026-12-11, R 4.5.3, conda env TCRprior).
# Nothing in this file was changed after it was run. Every section 24 figure
# reproduced exactly: 31/79 and 23/72, both intervals, four of eight
# informative strata, the conditional deficit 1.9493, and p = 0.8667. The
# reversed tie rule gives 1.4926, so RECONSTRUCTED CHOICE 1 is not inert and
# the stated rule still matched. Two documentation defects in section 24 were
# confirmed by the run and have been corrected there: the intervals are
# Clopper-Pearson and not Wilson, and the "10 eligible donors" paraphrase of
# the threshold selects 75 of 151 chains where the registered K >= 10 selects
# 54. Reproduction corroborates the computation only; see section 24.1 for why
# neither this script nor the original is a clean pre-registration.
# ===============================================================================
#
# ------------------------------- THE PROTOCOL ---------------------------------
# QUERY SET
#   Every distinct junction in refdata/caushi/caushi_labels.tsv, which is
#   derived from Caushi et al. Nature 2021 Supplementary Table 8 by the
#   committed tools/fetch_caushi_labels.py. 157 rows, 151 distinct junctions.
#   No junction carries both labels, so the label of a distinct junction is
#   unambiguous and the marginal counts need no tie rule.
#
# IDENTITY
#   "junction" only, passed EXPLICITLY. MEMO section 287 forbids inferring the
#   level from the presence of a column; measure_coverage.R records a defect
#   caused by omitting this argument.
#
# FLAG DEFINITION
#   population_status == "observed" AND n_detected >= 10.
#   K >= 10 is the threshold pre-registered in docs/feasibility.md section 13.
#   Section 24 paraphrases it as "at least 10 eligible DeWitt donors", which
#   names the wrong column; n_eligible is the denominator, not the count. The
#   section 13 wording ("union K >= 10") governs, because it is the registered
#   one. Both readings are reported so the discrepancy cannot hide.
#
# HYPOTHESIS AND TEST
#   Direction, fixed by the product's own asserted mechanism: chains detected in
#   many healthy donors are MORE likely to be virus-specific than
#   neoantigen-specific. So the one-sided alternative is
#       flag rate (viral) > flag rate (neoantigen).
#   Primary test: exact conditional test stratified by patient, upper tail.
#   Stratification is required because flag rate and label mix both vary by
#   patient, so the unstratified contrast is confounded by patient.
#   Only patients contributing BOTH labels are informative; a single-label
#   patient has a degenerate 2x2 and contributes no conditional information.
#   Secondary, descriptive only: unstratified Fisher exact, same direction, and
#   Clopper-Pearson intervals per label.
#
# RECONSTRUCTED CHOICE 1 -- cross-patient tie rule.
#   Three distinct junctions occur in two patients each. For the stratified test
#   each distinct junction must sit in exactly one stratum. Section 24 says a
#   "locked tie rule assigned those sequences before lookup" but does not state
#   it, and the protocol file is missing. This script assigns each to the
#   first patient id in sorted order: deterministic, independent of the label,
#   independent of the flag, and computable without seeing any result. All three
#   junctions are non_reactive, so this cannot move a sequence between labels.
#   Sensitivity to this choice is reported, because an arbitrary rule whose
#   result depends on it is not a result.
#
# SUPPORT RULE
#   A positive conditional effect in the stated direction AND p < 0.05.
#   Anything else is a failure to support, not evidence of the converse.
#
# WHAT A PASS WOULD AND WOULD NOT ESTABLISH  (MEMO revision 0.7, binding)
#   At most: the flag separates virus-specific from neoantigen-specific chains.
#   NOT that it identifies bystanders. The negative class here is virus-specific
#   by assay, not "non-reactive for any reason", and a user's candidate list is
#   largely bystanders of unknown specificity. Revision 0.2 item 6 is not lifted
#   by any result here: user-facing text keeps saying "detected in K of N healthy
#   donors" and never "bystander".
#   The publicness confound is reported WITH the result, not as a footnote:
#   virus-specific receptors, influenza especially, are known to be shared
#   between individuals, so a high flag rate on them is partly expected from
#   publicness alone. This measurement cannot separate "the screen detects
#   non-reactivity" from "the screen detects public chains, and virus-specific
#   chains happen to be public".
#   All 8 patients have lung cancer. Section 14's tumour-type confound is not
#   resolved by the larger n.
# ------------------------------------------------------------------------------
#
# Usage: Rscript tools/measure_specificity.R [reference_dir] [labels_tsv]

args <- commandArgs(trailingOnly = TRUE)
ref_dir <- if (length(args) >= 1L) args[[1]] else "refdata/dewitt_reference"
lab_path <- if (length(args) >= 2L) args[[2]] else "refdata/caushi/caushi_labels.tsv"

K_THRESHOLD <- 10L
ALPHA <- 0.05
N_ROWS_EXPECTED <- 157L
N_UNIQ_EXPECTED <- 151L

suppressMessages({
  if (requireNamespace("pkgload", quietly = TRUE) &&
      file.exists("DESCRIPTION")) pkgload::load_all(".", quiet = TRUE) else
        library(TCRprior)
})

lab <- read.delim(lab_path, stringsAsFactors = FALSE)
lab$junction_aa <- toupper(trimws(lab$junction_aa))
lab <- lab[nzchar(lab$junction_aa), ]

cat("rows:", nrow(lab), " distinct junctions:",
    length(unique(lab$junction_aa)), "\n")
if (nrow(lab) != N_ROWS_EXPECTED ||
    length(unique(lab$junction_aa)) != N_UNIQ_EXPECTED) {
  cat("REFUSING TO TEST: the query set is specified as", N_ROWS_EXPECTED,
      "rows /", N_UNIQ_EXPECTED, "distinct junctions; this file yields",
      nrow(lab), "/", length(unique(lab$junction_aa)),
      ".\nThe set changed after the protocol was written. Re-register first.\n")
  quit(status = 2L)
}

# A junction carrying both labels would make the marginal counts ambiguous and
# is not handled anywhere below. Establish it cannot happen before relying on it.
lbl <- tapply(lab$label, lab$junction_aa, function(z) length(unique(z)))
if (any(lbl > 1L)) {
  stop("junction(s) carry both labels: ",
       paste(names(lbl)[lbl > 1L], collapse = ", "),
       ". The protocol assumes unambiguous labels.", call. = FALSE)
}

# ---- RECONSTRUCTED CHOICE 1: one stratum per distinct junction ----
ord <- lab[order(lab$junction_aa, lab$patient), ]
uniq <- ord[!duplicated(ord$junction_aa), c("patient", "junction_aa", "label")]
multi <- names(which(tapply(lab$patient, lab$junction_aa,
                            function(z) length(unique(z))) > 1L))
cat("junctions in more than one patient:", length(multi),
    if (length(multi)) paste0(" (", paste(multi, collapse = ", "), ")") else "",
    "\n\n", sep = "")

ref <- load_reference(ref_dir)
on.exit(close_reference(ref), add = TRUE)
coh <- ref$cohorts$cohort_id[[1]]
cat("reference:", ref_dir, " cohort:", coh,
    " identity_level:", ref$cohorts$identity_level[[1]],
    " coverage_mode:", ref$cohorts$coverage_mode[[1]],
    " donors:", ref$cohorts$n_donors[[1]], "\n\n")

# -------------------------------------------------- positive control first
# An absence is indistinguishable from a broken query path, so establish the
# path finds something before counting anything it does not find.
probe <- assess_tcr(validate_tcr(data.frame(
  junction_aa = c("CASSLGQETQYF", "CASSWWWWWWWWWWWWWWWF"), chain = "TRB",
  stringsAsFactors = FALSE)), ref, cohorts = coh, identity = "junction")$summary
print(probe[, c("junction_aa", "population_status", "n_detected", "n_eligible")])
if (!any(probe$population_status == "observed")) {
  stop("positive control not found; the query path is broken and no absence ",
       "it reports can be trusted.", call. = FALSE)
}
if (!any(probe$population_status == "not_in_index")) {
  stop("the deliberately absent control was not not_in_index; absence ",
       "semantics are broken.", call. = FALSE)
}
cat("control: one present chain observed, one absent chain not_in_index.\n\n")

# -------------------------------------------------- the query
s <- assess_tcr(validate_tcr(data.frame(
  junction_aa = uniq$junction_aa, chain = "TRB", stringsAsFactors = FALSE)),
  ref, cohorts = coh, identity = "junction")$summary
s <- s[match(uniq$junction_aa, s$junction_aa), ]
stopifnot(identical(s$junction_aa, uniq$junction_aa))

uniq$status <- s$population_status
uniq$K <- ifelse(is.na(s$n_detected), 0L, s$n_detected)
uniq$n_eligible <- s$n_eligible
uniq$flag <- uniq$status == "observed" & uniq$K >= K_THRESHOLD
uniq$viral <- uniq$label == "non_reactive"

cat("coverage on this set: ")
print(table(uniq$status))
cat("\n")

# The section 24 paraphrase, computed so the two readings can be compared.
flag_alt <- uniq$status == "observed" &
  !is.na(uniq$n_eligible) & uniq$n_eligible >= K_THRESHOLD
cat(sprintf("flag under registered reading  (K >= %d):          %d of %d\n",
            K_THRESHOLD, sum(uniq$flag), nrow(uniq)))
cat(sprintf("flag under section 24 paraphrase (n_eligible >= %d): %d of %d\n",
            K_THRESHOLD, sum(flag_alt), nrow(uniq)))
if (sum(uniq$flag) != sum(flag_alt)) {
  cat("The two readings differ. The registered one (K) is used below.\n")
}
cat("\n")

# -------------------------------------------------- marginal, descriptive
tab <- table(factor(ifelse(uniq$viral, "viral", "neoantigen"),
                    c("viral", "neoantigen")),
             factor(ifelse(uniq$flag, "flag", "no_flag"),
                    c("flag", "no_flag")))
print(tab)
cat("\n")
for (g in c("viral", "neoantigen")) {
  sel <- if (g == "viral") uniq$viral else !uniq$viral
  k <- sum(uniq$flag[sel]); n <- sum(sel)
  ci <- clopper_pearson(k, n, conf_level = 0.95)
  cat(sprintf("%-11s %3d/%3d = %6.2f%%  (exact binomial 95%% CI %.2f%%-%.2f%%)\n",
              g, k, n, 100 * k / n, 100 * ci[[1]], 100 * ci[[2]]))
}
mf <- fisher.test(matrix(c(tab["viral", "flag"], tab["viral", "no_flag"],
                           tab["neoantigen", "flag"],
                           tab["neoantigen", "no_flag"]), 2),
                  alternative = "greater")
cat(sprintf("\nunstratified one-sided Fisher (viral > neoantigen) p = %.4f\n",
            mf$p.value))
cat("This is DESCRIPTIVE ONLY: it ignores patient, and both the flag rate and\n",
    "the label mix vary by patient. The stratified test below is primary.\n\n",
    sep = "")

# -------------------------------------------------- primary: exact conditional
# Conditional on each patient's margins and under the null of no association,
# the viral flagged count in a stratum is hypergeometric. The total across
# strata is their convolution, computed exactly rather than approximated.
strata <- split(uniq, uniq$patient)
info <- list()
cat("per-patient strata:\n")
for (p in names(strata)) {
  d <- strata[[p]]
  a <- sum(d$flag & d$viral); m <- sum(d$viral); n2 <- sum(!d$viral)
  kk <- sum(d$flag)
  informative <- m > 0L && n2 > 0L && kk > 0L && kk < nrow(d)
  cat(sprintf("  %-10s n=%2d viral=%2d neo=%2d flagged=%2d viral_flagged=%2d  %s\n",
              p, nrow(d), m, n2, kk, a,
              if (informative) "informative" else "degenerate"))
  if (informative) info[[p]] <- list(a = a, m = m, n = n2, k = kk)
}
cat("informative strata:", length(info), "of", length(strata), "\n\n")

if (!length(info)) {
  cat("No informative stratum. The stratified test is undefined on this set.\n")
  quit(status = 1L)
}

supp <- c(1)  # convolution of per-stratum hypergeometric distributions
offset <- 0L
for (st in info) {
  lo <- max(0L, st$k - st$n); hi <- min(st$k, st$m)
  pr <- stats::dhyper(lo:hi, st$m, st$n, st$k)
  newsupp <- numeric(length(supp) + length(pr) - 1L)
  for (i in seq_along(supp)) {
    idx <- i + seq_along(pr) - 1L
    newsupp[idx] <- newsupp[idx] + supp[[i]] * pr
  }
  supp <- newsupp
  offset <- offset + lo
}
s_obs <- sum(vapply(info, function(z) z$a, integer(1)))
vals <- offset + seq_along(supp) - 1L
supp <- supp / sum(supp)
expct <- sum(vals * supp)
p_upper <- sum(supp[vals >= s_obs])
diff <- s_obs - expct

cat(sprintf("viral flagged, summed over informative strata: %d\n", s_obs))
cat(sprintf("conditional null expectation:                  %.4f\n", expct))
cat(sprintf("observed minus expected:                       %+.4f\n", diff))
cat(sprintf("one-sided exact conditional p (upper tail):    %.4f\n\n", p_upper))

# sensitivity to RECONSTRUCTED CHOICE 1
if (length(multi)) {
  alt <- lab[order(lab$junction_aa, -xtfrm(lab$patient)), ]
  alt <- alt[!duplicated(alt$junction_aa), c("patient", "junction_aa", "label")]
  alt <- merge(alt, uniq[, c("junction_aa", "flag", "viral")],
               by = "junction_aa")
  as_ <- 0L; ae <- 0
  for (p in unique(alt$patient)) {
    d <- alt[alt$patient == p, ]
    m <- sum(d$viral); n2 <- sum(!d$viral); kk <- sum(d$flag)
    if (m > 0L && n2 > 0L && kk > 0L && kk < nrow(d)) {
      as_ <- as_ + sum(d$flag & d$viral); ae <- ae + kk * m / (m + n2)
    }
  }
  cat(sprintf("sensitivity, tie rule reversed (last patient id): obs %d vs exp %.4f (%+.4f)\n\n",
              as_, ae, as_ - ae))
}

cat("=========================== SUPPORT RULE ===========================\n")
cat(sprintf("required: positive conditional effect AND p < %.2f\n", ALPHA))
if (diff > 0 && p_upper < ALPHA) {
  cat("RESULT: SUPPORTED, within the stated scope only.\n")
  cat("This establishes at most that the flag separates virus-specific from\n",
      "neoantigen-specific chains in lung cancer. It does NOT establish that\n",
      "the flag identifies bystanders, and MEMO revision 0.2 item 6 stands:\n",
      "no user-facing text or column may say 'bystander'. Publicness is an\n",
      "unexcluded explanation and must be stated wherever this is stated.\n",
      sep = "")
} else {
  cat("RESULT: NOT SUPPORTED.\n")
  if (diff <= 0) {
    cat("The conditional effect is not in the hypothesised direction, so the\n",
        "p-value is beside the point: the data give no support to the claim.\n",
        sep = "")
  }
  cat("This is a failure to support, NOT evidence that the flag is useless:\n",
      "the stratified comparison rests on few informative strata and one\n",
      "tumour type. MEMO revision 0.6 item 1(b) remains unmet, so the\n",
      "developer preview stays in force.\n", sep = "")
}
cat("====================================================================\n")
