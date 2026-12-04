ref_dir <- demo_reference()
ref <- load_reference(ref_dir)
withr_teardown <- function() {
  close_reference(ref)
  unlink(ref_dir, recursive = TRUE)
}
on.exit(withr_teardown(), add = TRUE)

test_that("the demo reference declares itself synthetic and filtered", {
  expect_true(all(ref$cohorts$is_synthetic == 1L))
  expect_setequal(ref$cohorts$cohort_id,
                  c("syn_complete", "syn_filtered", "syn_alpha"))
  f <- ref$cohorts[ref$cohorts$cohort_id == "syn_filtered", ]
  expect_equal(f$coverage_mode, "filtered_index")
  expect_match(f$selection_rule, ">= 2 donors")
  expect_equal(ref$cohorts$n_eligible, rep(10L, 3))
})

test_that("K counts distinct donors, not rows", {
  # SYNSEQ2 is recorded twice for SYN01 and once for SYN04: K must be 2.
  x <- data.frame(junction_aa = "CASSYNTHCCCF", chain = "TRB",
                  stringsAsFactors = FALSE)
  r <- assess_tcr(x, ref, cohorts = "syn_complete")
  row <- r$prevalence[r$prevalence$stratum_type == "all", ]
  expect_equal(row$n_detected, 2L)
  expect_equal(row$n_eligible, 10L)
  expect_equal(row$status, "observed")
})

test_that("the denominator includes donors with no detection", {
  x <- data.frame(junction_aa = "CASSYNTHAAAF", chain = "TRB",
                  stringsAsFactors = FALSE)
  r <- assess_tcr(x, ref, cohorts = "syn_complete")
  row <- r$prevalence[r$prevalence$stratum_type == "all", ]
  expect_equal(c(row$n_detected, row$n_eligible), c(3L, 10L))
  expect_equal(row$detection_rate, 0.3)
  cp <- stats::binom.test(3, 10)$conf.int
  expect_equal(c(row$ci_low, row$ci_high), c(cp[1], cp[2]), tolerance = 1e-12)
})

test_that("a filtered index returns NA, and a complete one returns zero", {
  # SYNSEQ3 is in exactly 1 donor, so the >= 2 filter removes it.
  x <- data.frame(junction_aa = "CASSYNTHDDDF", chain = "TRB",
                  stringsAsFactors = FALSE)
  complete <- assess_tcr(x, ref, cohorts = "syn_complete")$prevalence
  complete <- complete[complete$stratum_type == "all", ]
  expect_equal(complete$status, "observed")
  expect_equal(complete$n_detected, 1L)

  filtered <- assess_tcr(x, ref, cohorts = "syn_filtered")$prevalence
  filtered <- filtered[filtered$stratum_type == "all", ]
  expect_equal(filtered$status, "not_in_index")
  expect_true(is.na(filtered$n_detected))
  expect_true(is.na(filtered$detection_rate))
  expect_true(is.na(filtered$ci_low))
  expect_true(is.na(filtered$ci_high))
  # N stays known even though K does not
  expect_equal(filtered$n_eligible, 10L)
  expect_match(filtered$ci_interpretation, "conflates zero")
})

test_that("absence from a complete index is a real zero with an interval", {
  x <- data.frame(junction_aa = "CASSYNTHMMMF", chain = "TRB",
                  stringsAsFactors = FALSE)
  p <- assess_tcr(x, ref, cohorts = "syn_complete")$prevalence
  p <- p[p$stratum_type == "all", ]
  expect_equal(p$status, "zero_observed")
  expect_equal(p$n_detected, 0L)
  expect_equal(p$detection_rate, 0)
  expect_equal(p$ci_low, 0)
  expect_equal(p$ci_high, stats::binom.test(0, 10)$conf.int[2],
               tolerance = 1e-12)
  expect_equal(p$one_sided_upper, 1 - 0.05^(1 / 10), tolerance = 1e-12)
  # the one-sided bound is strictly tighter and reported separately
  expect_true(p$one_sided_upper < p$ci_high)
})

test_that("K = N gives a lower bound below 1 and an upper bound of 1", {
  x <- data.frame(junction_aa = "CASSYNTHWWWF", chain = "TRB",
                  stringsAsFactors = FALSE)
  p <- assess_tcr(x, ref, cohorts = "syn_complete")$prevalence
  p <- p[p$stratum_type == "all", ]
  expect_equal(p$n_detected, 10L)
  expect_equal(p$ci_high, 1)
  expect_equal(p$ci_low, 0.025^(1 / 10), tolerance = 1e-12)
})

test_that("a chain the cohort does not index is unsupported, not zero", {
  x <- data.frame(junction_aa = "CAVSYNTHGGGW", chain = "TRA",
                  stringsAsFactors = FALSE)
  p <- assess_tcr(x, ref, cohorts = "syn_complete")$prevalence
  p <- p[p$stratum_type == "all", ]
  expect_equal(p$status, "unsupported_chain")
  expect_true(is.na(p$n_detected))
  # the TRA cohort does answer it
  p2 <- assess_tcr(x, ref, cohorts = "syn_alpha")$prevalence
  p2 <- p2[p2$stratum_type == "all", ]
  expect_equal(p2$status, "observed")
  expect_equal(p2$n_detected, 2L)
})

test_that("a v_family query is not silently answered by a junction index", {
  x <- data.frame(junction_aa = "CASSYNTHAAAF", chain = "TRB",
                  v_gene = "TRBV7-9*01", stringsAsFactors = FALSE)
  p <- assess_tcr(x, ref, cohorts = "syn_complete",
                  identity = "v_family")$prevalence
  p <- p[p$stratum_type == "all", ]
  expect_equal(p$status, "unsupported_identity")
  expect_true(is.na(p$n_detected))
})

test_that("untyped donors leave the HLA denominator, they do not join the negatives", {
  x <- data.frame(junction_aa = "CASSYNTHAAAF", chain = "TRB",
                  hla = "HLA-A*02:01", stringsAsFactors = FALSE)
  r <- assess_tcr(x, ref, cohorts = "syn_complete")
  s <- strata_table(r)
  s <- s[s$stratum_type == "hla", ]
  expect_equal(nrow(s), 2L)
  pos <- s[grepl(":positive$", s$stratum_value), ]
  neg <- s[grepl(":negative$", s$stratum_value), ]
  # 3 carriers (SYN01 homozygous counts once), 5 typed non-carriers,
  # 2 untyped excluded from both
  expect_equal(pos$n_eligible, 3L)
  expect_equal(neg$n_eligible, 5L)
  expect_equal(pos$n_eligible + neg$n_eligible, 8L)
  expect_equal(unique(s$n_excluded), 2L)
  # SYN01, SYN02 and SYN03 carry A*02:01 and all three have SYNSEQ1
  expect_equal(pos$n_detected, 3L)
  expect_equal(neg$n_detected, 0L)
})

test_that("an allele nobody carries yields no eligible donors, not a zero rate", {
  x <- data.frame(junction_aa = "CASSYNTHAAAF", chain = "TRB",
                  hla = "HLA-B*07:02", stringsAsFactors = FALSE)
  r <- assess_tcr(x, ref, cohorts = "syn_complete")
  expect_equal(nrow(strata_table(r)[strata_table(r)$stratum_type == "hla", ]), 0L)
})

test_that("the hla argument fills gaps but never overrides a given value", {
  x <- data.frame(junction_aa = c("CASSYNTHAAAF", "CASSYNTHEEEF"),
                  chain = "TRB", hla = c("HLA-A*02:01", NA),
                  stringsAsFactors = FALSE)
  r <- assess_tcr(x, ref, cohorts = "syn_complete", hla = "HLA-A*02:01")
  expect_equal(r$summary$hla, rep("HLA-A*02:01", 2))
  expect_error(assess_tcr(x, ref, hla = "HLA-A*01:01"), "conflicts with")
})

test_that("fatal input stops by default and can be dropped on request", {
  x <- data.frame(junction_aa = c("CASSYNTHAAAF", "CASSLGQETQYX"),
                  chain = "TRB", stringsAsFactors = FALSE)
  expect_error(assess_tcr(x, ref), "fatal input problems")
  r <- assess_tcr(x, ref, cohorts = "syn_complete", invalid = "drop")
  expect_equal(nrow(r$summary), 1L)
  expect_true("row_dropped" %in% r$diagnostics$code)
})

test_that("no primary cohort is named when there is a choice", {
  x <- data.frame(junction_aa = "CASSYNTHAAAF", chain = "TRB",
                  stringsAsFactors = FALSE)
  multi <- assess_tcr(x, ref)
  expect_true(is.na(multi$summary$primary_cohort_id))
  expect_true(is.na(multi$summary$n_detected))
  single <- assess_tcr(x, ref, cohorts = "syn_complete")
  expect_equal(single$summary$primary_cohort_id, "syn_complete")
  expect_equal(single$summary$n_detected, 3L)
})

test_that("input order is preserved and the input is not mutated", {
  x <- data.frame(junction_aa = c("CASSYNTHWWWF", "CASSYNTHAAAF",
                                  "CASSYNTHEEEF"),
                  chain = "TRB", stringsAsFactors = FALSE)
  before <- x
  r <- assess_tcr(x, ref, cohorts = "syn_complete")
  expect_identical(x, before)
  expect_equal(r$summary$junction_aa, before$junction_aa)
  expect_equal(nrow(r$summary), 3L)
})

test_that("metadata that looks like SQL or a spreadsheet formula is inert", {
  x <- data.frame(
    junction_aa = c("CASSYNTHAAAF", "CASSYNTHEEEF"), chain = "TRB",
    label = c("'); DROP TABLE observations; --", "=1+1"),
    stringsAsFactors = FALSE)
  r <- assess_tcr(x, ref, cohorts = "syn_complete")
  expect_equal(nrow(r$summary), 2L)
  # the reference survived
  expect_equal(nrow(DBI::dbGetQuery(ref$con,
                                    "SELECT * FROM observations LIMIT 1")), 1L)
  out <- tempfile(); on.exit(unlink(out, recursive = TRUE), add = TRUE)
  write_results(r, out, spreadsheet_safe = TRUE)
  csv <- readLines(file.path(out, "summary.csv"))
  expect_true(any(grepl("'=1\\+1", csv)))
})
