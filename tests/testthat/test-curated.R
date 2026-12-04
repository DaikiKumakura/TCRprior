cur_dir <- demo_curated()
cu <- load_curated(cur_dir)
on.exit({ close_curated(cu); unlink(cur_dir, recursive = TRUE) }, add = TRUE)

q <- function(junction, chain = "TRB", v_gene = NA_character_) {
  data.frame(junction_aa = junction, chain = chain, v_gene = v_gene,
             stringsAsFactors = FALSE)
}
ev <- function(...) curated_evidence(q(...), cu)$summary

test_that("the fixture declares itself synthetic", {
  expect_true(cu$is_synthetic)
  expect_equal(cu$n_records, 8L)
  expect_output(print(cu), "SYNTHETIC")
})

test_that("antigen source classification follows the pre-registered rule", {
  expect_equal(classify_antigen_source("Influenza A virus"), "non_tumour")
  expect_equal(classify_antigen_source("Homo sapiens (human)"), "tumour")
  # oncoviral antigens are on-target in a tumour, so they are not bystander
  expect_equal(classify_antigen_source("Human papillomavirus type 16"),
               "tumour")
  expect_equal(classify_antigen_source("Merkel cell polyomavirus (MCPyV)"),
               "tumour")
  expect_equal(classify_antigen_source("Human T-cell leukemia virus type 1"),
               "tumour")
  # a blank is unknown and is never folded into either class
  expect_equal(classify_antigen_source(""), "unknown")
  expect_equal(classify_antigen_source(NA), "unknown")
  expect_equal(classify_antigen_source(c("Influenza A virus", "", NA,
                                         "Homo sapiens")),
               c("non_tumour", "unknown", "unknown", "tumour"))
})

test_that("a non-tumour record is reported as a record, with no specificity claim", {
  s <- ev("CASSYNTHAAAF", v_gene = "TRBV7-9*01")
  expect_equal(s$curated_status, "curated_record_found")
  expect_equal(s$n_records, 1L)
  expect_equal(s$n_non_tumour, 1L)
  expect_equal(s$n_tumour, 0L)
  expect_true(grepl("curated_antigen_record", s$flags))
  # the wording must not assert recognition
  expect_match(s$interpretation, "not an assertion")
  expect_false(grepl("recognises that epitope\\.", s$interpretation))
})

test_that("absence is non-informative and says so", {
  s <- ev("CASSYNTHMMMF", v_gene = "TRBV7-9*01")
  expect_equal(s$curated_status, "no_curated_record")
  expect_equal(s$n_records, 0L)
  # NA, not FALSE: concordance is unknown when there is nothing to compare
  expect_true(is.na(s$any_v_family_concordant))
  expect_match(s$interpretation, "says nothing about")
  expect_match(s$interpretation, "not of what exists")
})

test_that("conflicting annotations are all shown and never resolved", {
  r <- curated_evidence(q("CASSYNTHCCCF", v_gene = "TRBV19*01"), cu)
  s <- r$summary
  expect_equal(s$n_records, 2L)
  expect_equal(s$n_distinct_source_organisms, 2L)
  expect_true(grepl("curated_annotation_conflicting", s$flags))
  expect_match(s$interpretation, "cannot all be this receptor")
  # both records survive into the detail table
  expect_equal(nrow(r$records), 2L)
  expect_equal(length(unique(r$records$source_organism)), 2L)
})

test_that("a tumour or oncoviral record is kept in its own category", {
  s <- ev("CASSYNTHEEEF", v_gene = "TRBV20-1*01")
  expect_equal(s$n_tumour, 1L)
  expect_equal(s$n_non_tumour, 0L)
  expect_true(grepl("curated_tumour_antigen_record", s$flags))
  expect_false(grepl("curated_antigen_record(;|$)", s$flags))

  onco <- ev("CASSYNTHDDDF", v_gene = "TRBV5-1*01")
  expect_equal(onco$n_tumour, 1L)
  expect_true(grepl("curated_tumour_antigen_record", onco$flags))
})

test_that("V-family discordance is flagged only when it is actually known", {
  # record carries V13, query carries V28: a real mismatch
  dis <- ev("CASSYNTHWWWF", v_gene = "TRBV28*01")
  expect_false(dis$any_v_family_concordant)
  expect_true(grepl("curated_v_family_discordant", dis$flags))

  # no V supplied: concordance is unknown, so no discordance may be claimed
  unk <- ev("CASSYNTHWWWF")
  expect_true(is.na(unk$any_v_family_concordant))
  expect_false(grepl("curated_v_family_discordant", unk$flags))

  # an alpha chain: the V-family parser is TRB-only, so unknown, not discordant
  a <- ev("CAVSYNTHGGGW", chain = "TRA", v_gene = "TRAV12-2*01")
  expect_equal(a$curated_status, "curated_record_found")
  expect_true(is.na(a$any_v_family_concordant))
  expect_false(grepl("curated_v_family_discordant", a$flags))
})

test_that("an unclassifiable record is flagged rather than passing silently", {
  s <- ev("CASSYNTHKKKF", v_gene = "TRBV19*01")
  expect_equal(s$n_unknown_class, 1L)
  expect_equal(s$n_non_tumour, 0L)
  expect_equal(s$n_tumour, 0L)
  expect_true(grepl("curated_record_unclassified", s$flags))
})

test_that("a beta query is not answered by an alpha record", {
  # CAVSYNTHGGGW exists only as a TRA record
  s <- ev("CAVSYNTHGGGW", chain = "TRB")
  expect_equal(s$curated_status, "no_curated_record")
})

test_that("no score, rank or single chosen specificity is produced", {
  r <- curated_evidence(q("CASSYNTHCCCF", v_gene = "TRBV19*01"), cu)
  nm <- c(names(r$summary), names(r$records))
  expect_false(any(grepl("score|rank|probability|confidence|predicted|likely",
                         nm, ignore.case = TRUE)))
  # no column names a single resolved specificity
  expect_false(any(grepl("^specificity$|^assigned|^best",
                         nm, ignore.case = TRUE)))
})

test_that("the leg declares itself experimental and carries its rights", {
  r <- curated_evidence(q("CASSYNTHAAAF", v_gene = "TRBV7-9*01"), cu)
  expect_equal(r$provenance$status, "experimental")
  expect_true(all(c("license", "commercial_use", "redistribution") %in%
                    names(r$provenance$sources)))
  expect_output(print(r), "EXPERIMENTAL")
})

test_that("a store refuses unusable input rather than storing it", {
  recs <- data.frame(chain = "TRB", junction_aa = "CASSBADX",
                     stringsAsFactors = FALSE)
  src <- data.frame(source_id = "s", name = "t", stringsAsFactors = FALSE)
  expect_error(build_curated(tempfile(), recs, src), "not valid amino-acid")
  expect_error(build_curated(tempfile(),
                             data.frame(chain = "TRB",
                                        stringsAsFactors = FALSE), src),
               "missing required column")
  expect_error(build_curated(tempfile(),
                             data.frame(chain = "TRG",
                                        junction_aa = "CASSLGQETQYF",
                                        stringsAsFactors = FALSE), src),
               "unrecognised chain")
  expect_error(build_curated(tempfile(),
                             data.frame(chain = "TRB",
                                        junction_aa = "CASSLGQETQYF",
                                        source_id = "nope",
                                        stringsAsFactors = FALSE), src),
               "absent from sources")
})

test_that("rights fields default to unknown, never to permissive", {
  p <- tempfile("cur-rights-")
  build_curated(p, data.frame(chain = "TRB", junction_aa = "CASSLGQETQYF",
                              stringsAsFactors = FALSE),
                data.frame(source_id = "s", name = "t",
                           stringsAsFactors = FALSE),
                is_synthetic = TRUE)
  on.exit(unlink(p, recursive = TRUE), add = TRUE)
  c2 <- load_curated(p)
  on.exit(close_curated(c2), add = TRUE)
  expect_equal(c2$sources$license, "unknown")
  expect_equal(c2$sources$redistribution, "unknown")
  expect_equal(c2$sources$commercial_use, "unknown")
})

test_that("a missing or stale store is refused", {
  expect_error(load_curated(tempfile()), "no curated.sqlite")
  p <- demo_curated()
  on.exit(unlink(p, recursive = TRUE), add = TRUE)
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(p, "curated.sqlite"))
  DBI::dbExecute(con, "UPDATE meta SET value='999' WHERE key='schema_version'")
  DBI::dbDisconnect(con)
  expect_error(load_curated(p), "schema version")
})

test_that("a large query set is batched past SQLite's parameter limit", {
  aa <- AA_ALPHABET
  grid <- expand.grid(a = aa, b = aa, c = aa, stringsAsFactors = FALSE)
  core <- paste0(grid$a, grid$b, grid$c)[seq_len(1800)]
  recs <- data.frame(chain = "TRB",
                     junction_aa = sprintf("CASS%sF", core),
                     source_organism = "Influenza A virus",
                     stringsAsFactors = FALSE)
  p <- tempfile("cur-big-")
  build_curated(p, recs, data.frame(source_id = "s", name = "t",
                                    stringsAsFactors = FALSE),
                is_synthetic = TRUE)
  cb <- load_curated(p)
  on.exit({ close_curated(cb); unlink(p, recursive = TRUE) }, add = TRUE)
  s <- curated_evidence(data.frame(junction_aa = recs$junction_aa,
                                   chain = "TRB", stringsAsFactors = FALSE),
                        cb)$summary
  expect_equal(nrow(s), 1800L)
  expect_true(all(s$curated_status == "curated_record_found"))
})

test_that("the curated leg never touches the population result", {
  # The two legs are reported side by side and must not reference each other
  # (MEMO revision 0.4 item 6). A shared object would make circular use easy.
  r <- curated_evidence(q("CASSYNTHAAAF", v_gene = "TRBV7-9*01"), cu)
  expect_false(any(c("n_detected", "n_eligible", "detection_rate", "ci_low",
                     "population_status") %in% names(r$summary)))
  expect_s3_class(r, "tcrprior_curated_result")
})
