# Pre-aggregated observations and the chunked build path. This is how the only
# real reference is built, so it needs the same scrutiny as the long form.

base_cohort <- data.frame(
  cohort_id = "agg", source_id = "s", label = "aggregated test cohort",
  species = "Homo sapiens", tissue = "t", assay = "a", chain = "TRB",
  identity_level = "v_family", coverage_mode = "filtered_index",
  selection_rule = "chains in >= 2 donors", version = "1",
  stringsAsFactors = FALSE)
base_donors <- data.frame(cohort_id = "agg",
                          donor_id = sprintf("D%02d", 0:9),
                          donor_index = 0:9, eligible = TRUE,
                          stringsAsFactors = FALSE)
base_sources <- data.frame(source_id = "s", name = "test source",
                           stringsAsFactors = FALSE)

agg_obs <- function(...) {
  data.frame(cohort_id = "agg", chain = "TRB", stringsAsFactors = FALSE, ...)
}

build_agg <- function(obs, ...) {
  p <- tempfile("agg-")
  build_reference(p, cohorts = base_cohort, donors = base_donors,
                  observations = obs, sources = base_sources,
                  is_synthetic = TRUE, ...)
  p
}

test_that("a donor set is stored and read back exactly", {
  p <- build_agg(agg_obs(v_family = c("V07", "V19"),
                         junction_aa = c("CASSAAAF", "CASSCCCF"),
                         donor_set = c("0 3 9", "1 2")))
  ref <- load_reference(p)
  on.exit({ close_reference(ref); unlink(p, recursive = TRUE) }, add = TRUE)

  r <- assess_tcr(data.frame(junction_aa = "CASSAAAF", chain = "TRB",
                             stringsAsFactors = FALSE), ref)
  row <- r$prevalence[r$prevalence$stratum_type == "all", ]
  expect_equal(row$n_detected, 3L)
  expect_equal(row$n_eligible, 10L)
  expect_equal(row$detection_rate, 0.3)
})

test_that("a junction query unions donors across V-families", {
  # The same CDR3 under two V-families, with one donor shared. A junction-level
  # query must report 3 distinct donors, not 4 observations.
  p <- build_agg(agg_obs(v_family = c("V07", "V19"),
                         junction_aa = c("CASSAAAF", "CASSAAAF"),
                         donor_set = c("0 1", "1 2")))
  ref <- load_reference(p)
  on.exit({ close_reference(ref); unlink(p, recursive = TRUE) }, add = TRUE)

  j <- assess_tcr(data.frame(junction_aa = "CASSAAAF", chain = "TRB",
                             stringsAsFactors = FALSE), ref)
  expect_equal(j$prevalence$n_detected[j$prevalence$stratum_type == "all"], 3L)

  # The stricter V-family query sees only its own family.
  v <- assess_tcr(data.frame(junction_aa = "CASSAAAF", chain = "TRB",
                             v_gene = "TRBV7-9*01", stringsAsFactors = FALSE),
                  ref, identity = "v_family")
  expect_equal(v$prevalence$n_detected[v$prevalence$stratum_type == "all"], 2L)
})

test_that("a bad donor set is refused rather than stored", {
  expect_error(build_agg(agg_obs(junction_aa = "CASSAAAF",
                                 donor_set = "0 10")),
               "outside 0\\.\\.9")
  expect_error(build_agg(agg_obs(junction_aa = "CASSAAAF",
                                 donor_set = "-1 2")),
               "outside 0\\.\\.9")
  expect_error(build_agg(agg_obs(junction_aa = "CASSAAAF", donor_set = "")),
               "empty donor_set")
  # a declared count that disagrees with the set is a parser bug upstream
  expect_error(build_agg(agg_obs(junction_aa = "CASSAAAF",
                                 donor_set = "0 1 2", n_detected = 2L)),
               "disagrees with donor_set")
  # duplicate keys would silently lose donors
  expect_error(build_agg(agg_obs(v_family = c("V07", "V07"),
                                 junction_aa = c("CASSAAAF", "CASSAAAF"),
                                 donor_set = c("0", "1"))),
               "duplicated")
  expect_error(build_agg(agg_obs(junction_aa = "CASSAAAF",
                                 donor_set = "0 1")[, c("cohort_id",
                                                        "junction_aa",
                                                        "donor_set")]),
               "missing required column")
})

test_that("a donor set is stored in canonical order", {
  p <- build_agg(agg_obs(junction_aa = "CASSAAAF", donor_set = "5 1 3"))
  ref <- load_reference(p)
  on.exit({ close_reference(ref); unlink(p, recursive = TRUE) }, add = TRUE)
  row <- DBI::dbGetQuery(ref$con, "SELECT n_detected, donor_set FROM observations")
  expect_equal(row$donor_set, "1 3 5")
  expect_equal(row$n_detected, 3L)
})

test_that("a repeated donor index is refused, not silently collapsed", {
  # Collapsing it would leave n_detected overstating the number of donors,
  # and would hide an unmerged duplicate sample upstream.
  expect_error(build_agg(agg_obs(junction_aa = "CASSAAAF",
                                 donor_set = "5 1 5 3")),
               "same donor index more than once")
})

test_that("chunked appending gives the same reference as one call", {
  obs <- agg_obs(v_family = c("V07", "V19", "V05", "V20"),
                 junction_aa = c("CASSAAAF", "CASSCCCF", "CASSDDDF",
                                 "CASSEEEF"),
                 donor_set = c("0 3 9", "1 2", "4 5 6 7", "8"))
  one <- build_agg(obs)

  many <- tempfile("agg-chunk-")
  build_reference(many, cohorts = base_cohort, donors = base_donors,
                  observations = NULL, sources = base_sources,
                  is_synthetic = TRUE)
  for (i in seq_len(nrow(obs))) {
    expect_equal(append_observations(many, obs[i, , drop = FALSE]), 1L)
  }
  finalize_reference(many)
  on.exit(unlink(c(one, many), recursive = TRUE), add = TRUE)

  q <- function(p) {
    ref <- load_reference(p)
    on.exit(close_reference(ref), add = TRUE)
    DBI::dbGetQuery(ref$con, paste("SELECT cohort_id, chain, v_family,",
                                   "junction_aa, n_detected, donor_set",
                                   "FROM observations ORDER BY junction_aa"))
  }
  expect_equal(q(one), q(many))
})

test_that("an unfinalized reference reports no rows rather than wrong rows", {
  p <- tempfile("agg-empty-")
  expect_message(
    build_reference(p, cohorts = base_cohort, donors = base_donors,
                    observations = NULL, sources = base_sources,
                    is_synthetic = TRUE),
    "append_observations")
  ref <- load_reference(p)
  on.exit({ close_reference(ref); unlink(p, recursive = TRUE) }, add = TRUE)
  r <- assess_tcr(data.frame(junction_aa = "CASSAAAF", chain = "TRB",
                             stringsAsFactors = FALSE), ref)
  # a filtered index with no rows yields unknown, never zero
  expect_equal(r$prevalence$status[r$prevalence$stratum_type == "all"],
               "not_in_index")
})

test_that("finalize restamps the checksum and is idempotent", {
  p <- build_agg(agg_obs(junction_aa = "CASSAAAF", donor_set = "0 1"))
  on.exit(unlink(p, recursive = TRUE), add = TRUE)
  m1 <- jsonlite::read_json(file.path(p, "manifest.json"),
                            simplifyVector = TRUE)
  expect_equal(m1$n_observations, 1L)
  expect_true(nzchar(m1$sqlite_sha256))

  append_observations(p, agg_obs(junction_aa = "CASSCCCF", donor_set = "2 3"))
  finalize_reference(p)
  m2 <- jsonlite::read_json(file.path(p, "manifest.json"),
                            simplifyVector = TRUE)
  expect_equal(m2$n_observations, 2L)
  # the stored checksum must track the file it describes
  expect_false(identical(m1$sqlite_sha256, m2$sqlite_sha256))
  expect_equal(m2$sqlite_sha256,
               digest::digest(file.path(p, "reference.sqlite"),
                              algo = "sha256", file = TRUE))

  # Calling it again is safe and keeps the row count, but the checksum may
  # move because ANALYZE rewrites SQLite's statistics pages. What must always
  # hold is that the recorded checksum describes the file on disk.
  finalize_reference(p)
  m3 <- jsonlite::read_json(file.path(p, "manifest.json"),
                            simplifyVector = TRUE)
  expect_equal(m3$n_observations, 2L)
  expect_equal(m3$sqlite_sha256,
               digest::digest(file.path(p, "reference.sqlite"),
                              algo = "sha256", file = TRUE))
})

test_that("appending to a directory with no reference is refused", {
  expect_error(append_observations(tempfile(),
                                   agg_obs(junction_aa = "CASSAAAF",
                                           donor_set = "0")),
               "no reference.sqlite")
  expect_error(finalize_reference(tempfile()), "no reference.sqlite")
})

test_that("HLA strata can be supplied as explicit carrier and non-carrier sets", {
  # This is how the real archive ships them: per-allele positive and negative
  # donor sets, with the remainder untyped.
  groups <- rbind(
    data.frame(cohort_id = "agg", stratum_type = "hla",
               donor_id = c("D00", "D01", "D02", "D03", "D04", "D05"),
               group_name = "HLA-A*02:01",
               group_value = c("positive", "positive", "negative", "negative",
                               "negative", "negative"),
               stringsAsFactors = FALSE),
    data.frame(cohort_id = "agg", stratum_type = "group",
               donor_id = c("D00", "D01", "D02"), group_name = "CMV",
               group_value = c("positive", "negative", "negative"),
               stringsAsFactors = FALSE))
  p <- tempfile("agg-strata-")
  build_reference(p, cohorts = base_cohort, donors = base_donors,
                  observations = agg_obs(junction_aa = "CASSAAAF",
                                         donor_set = "0 1 2"),
                  groups = groups, sources = base_sources,
                  is_synthetic = TRUE)
  ref <- load_reference(p)
  on.exit({ close_reference(ref); unlink(p, recursive = TRUE) }, add = TRUE)

  r <- assess_tcr(data.frame(junction_aa = "CASSAAAF", chain = "TRB",
                             hla = "HLA-A*02:01", stringsAsFactors = FALSE),
                  ref)
  s <- strata_table(r)
  hla <- s[s$stratum_type == "hla", ]
  expect_equal(nrow(hla), 2L)
  pos <- hla[grepl(":positive$", hla$stratum_value), ]
  neg <- hla[grepl(":negative$", hla$stratum_value), ]
  expect_equal(c(pos$n_detected, pos$n_eligible), c(2L, 2L))
  expect_equal(c(neg$n_detected, neg$n_eligible), c(1L, 4L))
  # the 4 donors listed in neither set are unknown, not negative
  expect_equal(unique(hla$n_excluded), 4L)
  expect_equal(sum(hla$n_eligible) + 4L, 10L)

  grp <- s[s$stratum_type == "group", ]
  expect_equal(grp$n_eligible[grepl("positive$", grp$stratum_value)], 1L)
  expect_equal(unique(grp$n_excluded), 7L)
})

test_that("an unqueryable or contradictory stratum is refused at build time", {
  # A low-resolution name could never match a normalised query allele.
  bad <- data.frame(cohort_id = "agg", stratum_type = "hla",
                    donor_id = "D00", group_name = "A2",
                    group_value = "positive", stringsAsFactors = FALSE)
  expect_error(
    build_reference(tempfile(), cohorts = base_cohort, donors = base_donors,
                    observations = agg_obs(junction_aa = "CASSAAAF",
                                           donor_set = "0"),
                    groups = bad, sources = base_sources,
                    is_synthetic = TRUE),
    "not two-field allele names")

  both <- data.frame(cohort_id = "agg", stratum_type = "group",
                     donor_id = c("D00", "D00"), group_name = "CMV",
                     group_value = c("positive", "negative"),
                     stringsAsFactors = FALSE)
  expect_error(
    build_reference(tempfile(), cohorts = base_cohort, donors = base_donors,
                    observations = agg_obs(junction_aa = "CASSAAAF",
                                           donor_set = "0"),
                    groups = both, sources = base_sources,
                    is_synthetic = TRUE),
    "both positive and negative")

  wrong_type <- data.frame(cohort_id = "agg", stratum_type = "haplotype",
                           donor_id = "D00", group_name = "X",
                           group_value = "positive", stringsAsFactors = FALSE)
  expect_error(
    build_reference(tempfile(), cohorts = base_cohort, donors = base_donors,
                    observations = agg_obs(junction_aa = "CASSAAAF",
                                           donor_set = "0"),
                    groups = wrong_type, sources = base_sources,
                    is_synthetic = TRUE),
    "stratum_type must be")
})

test_that("a query set larger than SQLite's parameter limit works", {
  # SQLite caps bound parameters per statement (999 in older builds), so the
  # lookup must batch. A real cancer-antigen query set runs to a few thousand.
  n <- 2500L
  # Built from the package's own alphabet, so every sequence is a valid
  # residue string: 20^3 = 8000 distinct cores, of which we take n.
  aa <- AA_ALPHABET
  grid <- expand.grid(a = aa, b = aa, c = aa, stringsAsFactors = FALSE)
  core <- paste0(grid$a, grid$b, grid$c)[seq_len(n)]
  obs <- agg_obs(junction_aa = sprintf("CASS%sF", core), donor_set = "0 1")
  expect_equal(anyDuplicated(obs$junction_aa), 0L)
  p <- build_agg(obs)
  ref <- load_reference(p)
  on.exit({ close_reference(ref); unlink(p, recursive = TRUE) }, add = TRUE)

  q <- data.frame(junction_aa = obs$junction_aa, chain = "TRB",
                  stringsAsFactors = FALSE)
  r <- assess_tcr(q, ref)
  rows <- r$prevalence[r$prevalence$stratum_type == "all", ]
  expect_equal(nrow(rows), nrow(obs))
  expect_true(all(rows$status == "observed"))
  expect_true(all(rows$n_detected == 2L))
})
