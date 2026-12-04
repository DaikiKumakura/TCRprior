test_that("the two-column minimum works and nothing else is required", {
  x <- data.frame(junction_aa = c("CASSLGQETQYF", "CAVRDSNYQLIW"),
                  chain = c("TRB", "TRA"), stringsAsFactors = FALSE)
  v <- validate_tcr(x)
  expect_s3_class(v, "tcrprior_input")
  expect_equal(nrow(v$data), 2L)
  expect_equal(v$data$query_id, c("Q000001", "Q000002"))
  expect_equal(sum(v$problems$severity == "fatal"), 0L)
})

test_that("missing required columns and empty input are refused", {
  expect_error(validate_tcr(data.frame(junction_aa = "CASSF")),
               "missing required column")
  expect_error(validate_tcr(data.frame(chain = "TRB")),
               "missing required column")
  expect_error(validate_tcr(data.frame(junction_aa = character(0),
                                       chain = character(0))),
               "no rows")
})

test_that("every invalid row is reported and no valid row is dropped", {
  x <- data.frame(
    junction_aa = c("CASSLGQETQYF", "", "CASS LGQETQYF", "CASSLGQETQYX",
                    "ACGTACGTACGTACGT", "CASSVALIDF"),
    chain = c("TRB", "TRB", "TRB", "TRB", "TRB", "TRG"),
    stringsAsFactors = FALSE)
  v <- validate_tcr(x)
  expect_equal(nrow(v$data), 6L)
  codes <- v$problems$code[v$problems$severity == "fatal"]
  expect_true(all(c("empty", "internal_whitespace", "bad_alphabet",
                    "nucleotide_like", "invalid_chain") %in% codes))
  # the valid first row has no fatal problem
  expect_false(1L %in% v$problems$row[v$problems$severity == "fatal"])
})

test_that("duplicate query ids are fatal but repeated sequences are kept", {
  dup_id <- data.frame(query_id = c("A", "A"),
                       junction_aa = c("CASSLGQETQYF", "CASSIRSSYEQYF"),
                       chain = "TRB", stringsAsFactors = FALSE)
  v <- validate_tcr(dup_id)
  expect_true("duplicate_query_id" %in% v$problems$code)

  dup_seq <- data.frame(junction_aa = rep("CASSLGQETQYF", 3), chain = "TRB",
                        stringsAsFactors = FALSE)
  v2 <- validate_tcr(dup_seq)
  expect_equal(nrow(v2$data), 3L)
  expect_equal(sum(v2$problems$severity == "fatal"), 0L)
})

test_that("receptor pairing is resolved, flagged or refused but never guessed", {
  ok <- data.frame(receptor_id = c("R1", "R1"),
                   junction_aa = c("CAVRDSNYQLIW", "CASSLGQETQYF"),
                   chain = c("TRA", "TRB"), stringsAsFactors = FALSE)
  expect_equal(unique(validate_tcr(ok)$data$pairing), "paired")

  single <- data.frame(receptor_id = "R1", junction_aa = "CASSLGQETQYF",
                       chain = "TRB", stringsAsFactors = FALSE)
  expect_equal(validate_tcr(single)$data$pairing, "singleton")

  two_beta <- data.frame(receptor_id = c("R1", "R1"),
                         junction_aa = c("CASSLGQETQYF", "CASSIRSSYEQYF"),
                         chain = c("TRB", "TRB"), stringsAsFactors = FALSE)
  v <- validate_tcr(two_beta)
  expect_equal(unique(v$data$pairing), "ambiguous")
  expect_true("ambiguous_receptor" %in% v$problems$code)
})

test_that("raw values survive normalisation", {
  x <- data.frame(junction_aa = " casslgqetqyf ", chain = " Beta ",
                  v_gene = "TCRBV6-5*01", hla = "a*02:01",
                  stringsAsFactors = FALSE)
  v <- validate_tcr(x)
  expect_equal(v$data$junction_aa, "CASSLGQETQYF")
  expect_equal(v$data$junction_aa_raw, " casslgqetqyf ")
  expect_equal(v$data$chain, "TRB")
  expect_equal(v$data$v_family, "V06")
  expect_equal(v$data$hla, "HLA-A*02:01")
  expect_equal(v$data$hla_raw, "a*02:01")
})

test_that("AIRR input refuses cdr3_aa instead of silently using it", {
  p <- tempfile(fileext = ".tsv")
  write.table(data.frame(cdr3_aa = "ASSLGQETQY", locus = "TRB"), p,
              sep = "\t", row.names = FALSE, quote = FALSE)
  expect_error(read_tcr(p, format = "airr"), "cdr3_aa excludes")

  p2 <- tempfile(fileext = ".tsv")
  write.table(data.frame(junction_aa = "CASSLGQETQYF", locus = "TRB",
                         v_call = "TRBV7-9*01"), p2,
              sep = "\t", row.names = FALSE, quote = FALSE)
  x <- read_tcr(p2, format = "airr")
  expect_true(all(c("junction_aa", "chain", "v_gene") %in% names(x)))
  expect_equal(x$chain, "TRB")
})
