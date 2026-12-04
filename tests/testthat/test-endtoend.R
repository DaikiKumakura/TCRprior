test_that("the whole workflow runs offline and is reproducible", {
  dir <- demo_reference()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  ref <- load_reference(dir)
  on.exit(close_reference(ref), add = TRUE)

  x <- read_tcr(demo_candidates_path())
  expect_true(all(c("junction_aa", "chain") %in% names(x)))

  r1 <- assess_tcr(x, ref, cohorts = "syn_complete")
  r2 <- assess_tcr(x, ref, cohorts = "syn_complete")
  # every analytic field must match; only the timestamps may differ
  expect_equal(r1$summary, r2$summary)
  expect_equal(r1$prevalence, r2$prevalence)
  expect_equal(r1$provenance$arguments, r2$provenance$arguments)
  expect_false(identical(r1$provenance$finished_utc, ""))

  out <- tempfile("tcrprior-out-")
  on.exit(unlink(out, recursive = TRUE), add = TRUE)
  write_results(r1, out)
  files <- c("summary.csv", "prevalence.csv", "strata.csv", "diagnostics.csv",
             "provenance.json", "README.txt")
  expect_true(all(file.exists(file.path(out, files))))
  # all tables present even when empty, with headers
  diag <- read.csv(file.path(out, "diagnostics.csv"), stringsAsFactors = FALSE)
  expect_true(all(c("row", "query_id", "field", "code", "severity",
                    "message") %in% names(diag)))
  # the synthetic warning is unmissable
  expect_true(any(grepl("SYNTHETIC", readLines(file.path(out, "README.txt")))))
  # 0 and NA stay distinct on disk
  prev <- readLines(file.path(out, "prevalence.csv"))
  expect_true(any(grepl("zero_observed", prev)))
  # refuse to overwrite silently
  expect_error(write_results(r1, out), "already exist")
  expect_silent(write_results(r1, out, overwrite = TRUE))
})

test_that("no donor identifiers leak into the exported provenance", {
  dir <- demo_reference()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  ref <- load_reference(dir)
  on.exit(close_reference(ref), add = TRUE)
  r <- assess_tcr(read_tcr(demo_candidates_path()), ref,
                  cohorts = "syn_complete")
  out <- tempfile(); on.exit(unlink(out, recursive = TRUE), add = TRUE)
  write_results(r, out)
  blob <- paste(unlist(lapply(list.files(out, full.names = TRUE), readLines)),
                collapse = "\n")
  expect_false(grepl("SYN0[0-9]", blob))
})

test_that("plots are returned for data, no data and unknown data", {
  skip_if_not_installed("ggplot2")
  dir <- demo_reference()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  ref <- load_reference(dir)
  on.exit(close_reference(ref), add = TRUE)
  r <- assess_tcr(read_tcr(demo_candidates_path()), ref,
                  cohorts = "syn_complete")
  for (ty in c("prevalence", "coverage", "strata")) {
    g <- plot(r, type = ty)
    expect_s3_class(g, "ggplot")
    expect_silent(invisible(ggplot2::ggplot_build(g)))
  }
  # a result with nothing estimable still yields a plot, not an error
  only_na <- assess_tcr(data.frame(junction_aa = "CASSYNTHDDDF",
                                   chain = "TRB", stringsAsFactors = FALSE),
                        ref, cohorts = "syn_filtered")
  g <- plot(only_na, type = "prevalence")
  expect_s3_class(g, "ggplot")
  expect_warning(plot(r, type = "prevalence", max_queries = 1L),
                 "raise max_queries")
})

test_that("a reference cannot be written through and a bad schema is refused", {
  dir <- demo_reference()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  ref <- load_reference(dir)
  expect_error(DBI::dbExecute(ref$con, "DELETE FROM observations"))
  close_reference(ref)

  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(dir, "reference.sqlite"))
  DBI::dbExecute(con, "UPDATE meta SET value='999' WHERE key='schema_version'")
  DBI::dbDisconnect(con)
  expect_error(load_reference(dir), "schema version")
})

test_that("a missing or half-built reference errors clearly", {
  expect_error(load_reference(tempfile()), "no reference.sqlite")
  d <- demo_reference()
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  expect_error(demo_reference(d), "already exists")
  expect_silent(demo_reference(d, overwrite = TRUE))
  # a half-written build leaves no reference.sqlite behind
  expect_false(file.exists(file.path(d, "reference.sqlite.building")))
})

test_that("install_reference does not pretend a release exists", {
  expect_error(install_reference("core", "v1"), "no reviewed release")
})
