# Build a TCRprior reference from the DeWitt et al. 2018 public-TCR archive.
#
#   DeWitt WS, Smith A, Schoch G, Hansen JA, Matsen FA 4th, Bradley P.
#   Human T cell receptor occurrence patterns encode immune history, genetic
#   background, and receptor specificity. eLife 2018;7:e38358.
#   Data: Zenodo record 1248193, CC BY 4.0.
#   Underlying repertoires: Emerson et al. 2017, dx.doi.org/10.21417/B7001Z.
#
# WHAT THIS BUILDS, AND THE ONE THING IT CANNOT
#
# The archive's occurrence matrix is CENSORED: it retains only chains seen in
# at least two of the 666 donors. The cohort is therefore registered as
#   coverage_mode = "filtered_index"
# which makes the query layer report an absent chain as `not_in_index` (K is
# NA) and never as `zero_observed` (K is 0). This is not a limitation of the
# code; it is what the data can support. A chain in exactly one donor and a
# chain in no donor are indistinguishable here. Do not relabel this cohort
# `complete_observed` to make zeros appear - the zeros would be false.
#
# This script does NOT download anything. Fetch and verify the archive
# yourself, then pass the extracted directory in. Extraction note: many
# members of the companion clustering directory have ':' in their names (HLA
# allele names), which Windows cannot write; extract with ':' replaced, e.g.
# by '~'. The files this script reads are not among them.
#
# Memory: the matrix is streamed and appended in chunks, so peak memory is set
# by the chunk size, not by the 11 million rows.
#
# Usage:
#   Rscript data-raw/ingest_dewitt.R <extracted_dir> <output_dir> [max_rows]
#
# max_rows truncates for a smoke test. A truncated build is NOT a valid
# reference: it is written with a selection_rule that says so.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop("usage: Rscript data-raw/ingest_dewitt.R <extracted_dir> <output_dir> [max_rows]",
       call. = FALSE)
}
src <- normalizePath(args[[1]], mustWork = TRUE)
out <- args[[2]]
max_rows <- if (length(args) >= 3L) as.integer(args[[3]]) else NA_integer_
truncated <- !is.na(max_rows)

suppressMessages({
  if (requireNamespace("pkgload", quietly = TRUE) &&
      file.exists("DESCRIPTION")) pkgload::load_all(".", quiet = TRUE) else
        library(TCRprior)
})

COHORT <- "dewitt2018_trb"
CHUNK <- 250000L

# ---------------------------------------------------------------- locate files
find_one <- function(name, required = TRUE) {
  hit <- list.files(src, pattern = paste0("^", name, "$"), recursive = TRUE,
                    full.names = TRUE)
  if (!length(hit)) {
    if (required) stop("cannot find ", name, " under ", src, call. = FALSE)
    return(NA_character_)
  }
  hit[[1]]
}
matrix_file <- find_one("pubtcrs_matrix\\.txt")
hla_file <- find_one("HLA_features\\.txt", required = FALSE)
cmv_file <- find_one("CMV_features\\.txt", required = FALSE)
message("matrix: ", matrix_file)

# ------------------------------------------------------------------ line parse
# Each line is, verbatim:
#   tcr: V01,CTFQETQYF num_subjects: 2 of: 666 subjects: 2 265
# Donor indices are 0-based positions into the repertoire list. They are kept
# as a string, because that is already the storage format the reference uses:
# no numeric parsing on the 11M-row pass, and donor lists are decoded only for
# the handful of rows a query matches.
N_RE <- "^.* of: ([0-9]+) subjects:.*$"

parse_block <- function(lines) {
  key <- sub(" num_subjects:.*$", "", sub("^tcr: ", "", lines))
  list(v_family = sub(",.*$", "", key),
       junction_aa = sub("^[^,]*,", "", key),
       n_detected = as.integer(sub("^.* num_subjects: ([0-9]+) of:.*$", "\\1",
                                   lines)),
       donor_set = sub("^.* subjects: ", "", lines))
}

# The matrix declares the cohort size on every line; read it from the first.
first <- readLines(matrix_file, n = 1L, warn = FALSE)
if (!startsWith(first, "tcr: ")) {
  stop("the first line of ", matrix_file, " is not a 'tcr: ' record:\n  ",
       substr(first, 1, 120), call. = FALSE)
}
n_donors <- as.integer(sub(N_RE, "\\1", first))
message("donors declared by the matrix: ", n_donors)

# ------------------------------------------------------------------- metadata
# The archive ships no subject-identifier list. Its README states the mapping
# explicitly: repertoire indices 0-665 are the Adaptive *.tsv files of Emerson
# et al. sorted in numerically increasing order. Those filenames are not in
# this archive, so donors are named by their index - faithful, because the
# index is the only identifier this dataset provides.
donor_ids <- sprintf("D%03d", seq_len(n_donors) - 1L)
donors <- data.frame(cohort_id = COHORT, donor_id = donor_ids,
                     donor_index = seq_len(n_donors) - 1L,  # 0-based, as in the file
                     eligible = TRUE, stringsAsFactors = FALSE)

# A features file line is:
#   feature: <name> num_positives: <np> positives: <i ...> \
#            num_negatives: <nn> negatives: <j ...>
# Donors in neither list are untyped for that feature. np + nn < 666 for most
# alleles, and those untyped donors must never become non-carriers.
parse_features <- function(path, stratum_type) {
  if (is.na(path) || !file.exists(path)) return(NULL)
  lines <- readLines(path, warn = FALSE)
  lines <- lines[startsWith(lines, "feature: ")]
  out <- vector("list", length(lines))
  for (i in seq_along(lines)) {
    ln <- lines[[i]]
    name <- sub("^feature: (.*?) num_positives:.*$", "\\1", ln)
    np <- as.integer(sub("^.* num_positives: ([0-9]+) .*$", "\\1", ln))
    nn <- as.integer(sub("^.* num_negatives: ([0-9]+) .*$", "\\1", ln))
    pos <- as.integer(strsplit(trimws(
      sub("^.* positives: (.*) num_negatives:.*$", "\\1", ln)), " +")[[1]])
    neg <- as.integer(strsplit(trimws(
      sub("^.* negatives: (.*)$", "\\1", ln)), " +")[[1]])
    pos <- pos[!is.na(pos)]; neg <- neg[!is.na(neg)]
    # the file states its own counts; check the parse against them
    if (length(pos) != np || length(neg) != nn) {
      stop("feature '", name, "': declared ", np, "/", nn,
           " positives/negatives but parsed ", length(pos), "/", length(neg),
           call. = FALSE)
    }
    if (length(intersect(pos, neg))) {
      stop("feature '", name, "' lists donors as both positive and negative.",
           call. = FALSE)
    }
    rng <- c(pos, neg)
    if (length(rng) && (min(rng) < 0L || max(rng) >= n_donors)) {
      stop("feature '", name, "' has a donor index outside 0..",
           n_donors - 1L, call. = FALSE)
    }
    out[[i]] <- data.frame(
      cohort_id = COHORT, stratum_type = stratum_type,
      donor_id = donor_ids[c(pos, neg) + 1L], group_name = name,
      group_value = rep(c("positive", "negative"), c(np, nn)),
      stringsAsFactors = FALSE)
  }
  res <- do.call(rbind, out)
  message(basename(path), ": ", length(lines), " feature(s), ", nrow(res),
          " donor-feature rows")
  res
}

# HLA single-allele occurrence patterns and CMV serostatus. Both files give
# carrier and confirmed non-carrier sets directly, so no assumption about
# typing coverage is needed and the untyped remainder stays unknown.
strata_rows <- rbind(parse_features(hla_file, "hla"),
                     parse_features(cmv_file, "group"))
if (!is.null(strata_rows)) {
  cov <- tapply(strata_rows$donor_id, strata_rows$group_name, length)
  message("typing coverage across features: min ", min(cov), " of ", n_donors,
          ", max ", max(cov), ", median ", stats::median(cov))
}

cohorts <- data.frame(
  cohort_id = COHORT,
  source_id = "dewitt2018",
  label = paste("DeWitt et al. 2018 public TRB occurrence matrix",
                if (truncated) "(TRUNCATED SMOKE TEST)" else ""),
  species = "Homo sapiens", tissue = "peripheral_blood",
  assay = "immunoSEQ_gDNA_TRB",
  chain = "TRB",
  # The matrix key is "<V-family>,<CDR3>", so the native identity is V-family.
  identity_level = "v_family",
  coverage_mode = "filtered_index",
  selection_rule = paste0(
    "Retains only TRB chains observed in at least 2 of ", n_donors,
    " donors (K >= 2 censoring applied by the data authors). A chain absent ",
    "from this index was seen in 0 or 1 donors; the two cannot be ",
    "distinguished, so absence is reported as unknown, never as zero.",
    if (truncated) paste0(" *** TRUNCATED to the first ", max_rows,
                          " rows for a smoke test; NOT a valid reference. ***")
    else ""),
  version = if (truncated) "zenodo-1248193-TRUNCATED" else "zenodo-1248193",
  stringsAsFactors = FALSE)

sources <- data.frame(
  source_id = "dewitt2018",
  name = "DeWitt et al. 2018 public TCR occurrence matrix (eLife 7:e38358)",
  version = "Zenodo 1248193",
  license = "CC BY 4.0",
  commercial_use = "allowed with attribution",
  redistribution = "allowed with attribution",
  notes = paste("Underlying repertoires from Emerson et al. 2017",
                "(dx.doi.org/10.21417/B7001Z). Index censored at K >= 2.",
                "Cite both papers. This build is local; nothing is",
                "redistributed by TCRprior."),
  stringsAsFactors = FALSE)

message("creating reference in ", out, " ...")
build_reference(out, cohorts = cohorts, donors = donors,
                observations = NULL, hla_calls = NULL,
                groups = strata_rows, sources = sources,
                is_synthetic = FALSE, overwrite = TRUE)

# ------------------------------------------------------- stream the matrix
con <- file(matrix_file, "r")
on.exit(try(close(con), silent = TRUE), add = TRUE)

rows <- 0L
k_counts <- integer(0)   # tabulated K, so memory does not grow with rows
t0 <- Sys.time()

repeat {
  lines <- readLines(con, n = CHUNK, warn = FALSE)
  if (!length(lines)) break
  lines <- lines[startsWith(lines, "tcr: ")]
  if (!length(lines)) next
  if (truncated && rows + length(lines) > max_rows) {
    lines <- lines[seq_len(max_rows - rows)]
  }

  # every line must declare the same N, or the denominator is not a constant
  ns <- unique(as.integer(sub(N_RE, "\\1", lines)))
  if (length(ns) != 1L || ns != n_donors) {
    stop("the matrix declares more than one cohort size: ",
         paste(ns, collapse = ", "), call. = FALSE)
  }

  p <- parse_block(lines)

  # Independent consistency check, run on every row: the declared
  # num_subjects must equal the length of the donor list. This checks the
  # parser and the file together, without relying on the paper.
  counted <- lengths(strsplit(p$donor_set, " ", fixed = TRUE))
  bad <- which(counted != p$n_detected)
  if (length(bad)) {
    stop("num_subjects disagrees with the donor list on ", length(bad),
         " row(s); first offender:\n  ", lines[bad[1]], call. = FALSE)
  }
  if (any(p$n_detected < 2L)) {
    stop("found a row with num_subjects < 2, which contradicts the archive's ",
         "documented K >= 2 censoring. Investigate before building.",
         call. = FALSE)
  }

  append_observations(out, data.frame(
    cohort_id = COHORT, chain = "TRB", v_family = p$v_family,
    junction_aa = p$junction_aa, n_detected = p$n_detected,
    donor_set = p$donor_set, stringsAsFactors = FALSE))

  tb <- tabulate(p$n_detected, nbins = n_donors)
  k_counts <- if (!length(k_counts)) tb else k_counts + tb
  rows <- rows + length(lines)
  if (rows %% 1000000L < CHUNK) {
    message(sprintf("  %d rows (%.0f s)", rows,
                    as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
  if (truncated && rows >= max_rows) {
    message("stopping early at ", rows, " rows (max_rows)")
    break
  }
}
close(con)
message("rows parsed: ", rows)

finalize_reference(out)

# --------------------------------------------------- measured, not asserted
k_vals <- which(k_counts > 0L)
stats_measured <- c(n_rows = rows, n_donors = n_donors,
                    k_min = min(k_vals), k_max = max(k_vals),
                    k_eq_2 = k_counts[2])
print(stats_measured)
message(sprintf("share of rows at K = 2: %.2f%%",
                100 * stats_measured[["k_eq_2"]] / rows))

ref <- load_reference(out)
print(ref)

# ------------------------------------------------- cross-check the stored K
# Independent of the parse above: ask the database what it stored and compare
# against the counts measured while streaming.
db <- DBI::dbGetQuery(ref$con, paste(
  "SELECT COUNT(*) AS n, MIN(n_detected) AS k_min, MAX(n_detected) AS k_max,",
  "SUM(n_detected = 2) AS k_eq_2 FROM observations"))
print(db)
stopifnot(db$n == stats_measured[["n_rows"]],
          db$k_min == stats_measured[["k_min"]],
          db$k_max == stats_measured[["k_max"]],
          db$k_eq_2 == stats_measured[["k_eq_2"]])
message("stored K values agree with the values measured during parsing.")

# A stronger invariant, checked in SQL against the stored rows themselves
# rather than against the parse: n_detected must equal the number of donor
# indices actually in donor_set. This catches a row whose count was taken
# before the set was canonicalised, which the comparison above cannot see
# because both of its sides come from the same parsed counts.
bad_k <- DBI::dbGetQuery(ref$con, paste(
  "SELECT COUNT(*) AS n FROM observations WHERE n_detected <>",
  "length(donor_set) - length(replace(donor_set, ' ', '')) + 1"))$n
if (bad_k != 0L) {
  stop(bad_k, " stored row(s) have n_detected disagreeing with the number of ",
       "donor indices in donor_set. The reference is wrong; do not use it.",
       call. = FALSE)
}
message("every stored n_detected equals the size of its donor set.")

# Pick a chain the index really does contain, so the "present" case is not a
# guess, and one that cannot plausibly be in it.
present <- DBI::dbGetQuery(ref$con, paste(
  "SELECT junction_aa, n_detected FROM observations",
  "ORDER BY n_detected DESC LIMIT 1"))
ABSENT <- "CASSWWWWWWWWWWWWWWWF"

probe <- assess_tcr(
  data.frame(junction_aa = c(present$junction_aa, ABSENT), chain = "TRB",
             hla = "HLA-A*02:01", stringsAsFactors = FALSE),
  ref, cohorts = COHORT)
print(probe$prevalence[probe$prevalence$stratum_type == "all",
                       c("junction_aa", "n_detected", "n_eligible", "status",
                         "detection_rate", "ci_low", "ci_high")])

hit <- probe$prevalence[probe$prevalence$junction_aa == present$junction_aa &
                          probe$prevalence$stratum_type == "all", ]
# A junction-level query unions donors across V-families, so its K must be at
# least the largest single-family K and at most the sum of them. Equality with
# the largest family would mean the union was never taken; exceeding the sum
# would mean donors were double-counted.
fam <- DBI::dbGetQuery(ref$con, paste(
  "SELECT MAX(n_detected) AS k_max, SUM(n_detected) AS k_sum,",
  "COUNT(*) AS n_fam FROM observations WHERE cohort_id = ? AND",
  "chain = 'TRB' AND junction_aa = ?"),
  params = list(COHORT, present$junction_aa))
message(sprintf("%s: %d V-family row(s), max family K = %d, sum = %d, union = %d",
                present$junction_aa, fam$n_fam, fam$k_max, fam$k_sum,
                hit$n_detected))
stopifnot(hit$status == "observed", hit$n_eligible == n_donors,
          hit$n_detected >= fam$k_max, hit$n_detected <= fam$k_sum,
          hit$n_detected <= n_donors)

absent <- probe$prevalence[probe$prevalence$junction_aa == ABSENT &
                             probe$prevalence$stratum_type == "all", ]
stopifnot(absent$status == "not_in_index", is.na(absent$n_detected),
          is.na(absent$ci_low), absent$n_eligible == n_donors)
message("absence is reported as not_in_index with K = NA, as required.")

# HLA and CMV strata: the denominators must exclude untyped donors rather
# than treat them as non-carriers.
s <- strata_table(probe)
print(s[, c("stratum_type", "stratum_value", "n_detected", "n_eligible",
            "n_excluded")])
hla_rows <- s[s$stratum_type == "hla", ]
if (nrow(hla_rows)) {
  stopifnot(sum(hla_rows$n_eligible) + hla_rows$n_excluded[1] == n_donors,
            all(hla_rows$n_excluded > 0))
  message("HLA strata exclude ", hla_rows$n_excluded[1],
          " untyped donors from the denominator, as required.")
}
cmv_rows <- s[s$stratum_type == "group", ]
if (nrow(cmv_rows)) {
  stopifnot(sum(cmv_rows$n_eligible) + cmv_rows$n_excluded[1] == n_donors)
  message("CMV strata: ", paste(sprintf("%s n=%d", cmv_rows$stratum_value,
                                        cmv_rows$n_eligible),
                                collapse = ", "), "; ",
          cmv_rows$n_excluded[1], " untyped excluded.")
}

close_reference(ref)
message("done: ", normalizePath(out))
