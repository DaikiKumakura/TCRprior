#' Write a result to a directory
#'
#' Writes `summary.csv`, `prevalence.csv`, `strata.csv`, `diagnostics.csv`,
#' `provenance.json` and a `README.txt` describing the fields. Every table is
#' written even when empty, with its headers, so a downstream script never has
#' to guess whether a file is missing or just has no rows.
#'
#' @param x a `tcrprior_result`.
#' @param path output directory.
#' @param overwrite allow writing into a directory that already holds these
#'   files.
#' @param spreadsheet_safe prefix a leading `=`, `+`, `-` or `@` in character
#'   columns with a single quote so a spreadsheet cannot execute it as a
#'   formula. Off by default because it changes the bytes of the primary
#'   machine-readable output.
#' @return `path`, invisibly.
#' @export
write_results <- function(x, path, overwrite = FALSE,
                          spreadsheet_safe = FALSE) {
  if (!inherits(x, "tcrprior_result")) {
    stop("x must be a tcrprior_result.", call. = FALSE)
  }
  files <- c("summary.csv", "prevalence.csv", "strata.csv", "diagnostics.csv",
             "provenance.json", "README.txt")
  if (grepl("^[~]", path)) path <- path.expand(path)
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE)
  } else {
    existing <- file.exists(file.path(path, files))
    if (any(existing) && !overwrite) {
      stop("these files already exist in ", path, ": ",
           paste(files[existing], collapse = ", "),
           " (pass overwrite = TRUE)", call. = FALSE)
    }
  }
  prep <- function(df) {
    if (!spreadsheet_safe) return(df)
    for (nm in names(df)) {
      if (is.character(df[[nm]])) {
        hit <- !is.na(df[[nm]]) & grepl("^[=+@-]", df[[nm]])
        df[[nm]][hit] <- paste0("'", df[[nm]][hit])
      }
    }
    df
  }
  wr <- function(df, f) {
    utils::write.csv(prep(df), file.path(path, f), row.names = FALSE,
                     na = "NA", fileEncoding = "UTF-8")
  }
  wr(x$summary, "summary.csv")
  wr(x$prevalence[x$prevalence$stratum_type == "all", , drop = FALSE],
     "prevalence.csv")
  wr(strata_table(x), "strata.csv")
  wr(x$diagnostics, "diagnostics.csv")
  jsonlite::write_json(x$provenance, file.path(path, "provenance.json"),
                       auto_unbox = TRUE, pretty = TRUE, null = "null")
  writeLines(readme_text(x), file.path(path, "README.txt"), useBytes = TRUE)
  invisible(path)
}

#' @keywords internal
readme_text <- function(x) {
  syn <- isTRUE(x$summary$is_synthetic[1])
  c(
    "TCRprior results",
    "================",
    "",
    if (syn) c("*** THESE RESULTS COME FROM A SYNTHETIC REFERENCE.",
               "*** Every sequence and donor in it is invented. They are not",
               "*** biological findings. ***", "") else character(0),
    "Research use only. What this output says and does not say:",
    "",
    "  It says: how many donors of a named reference cohort the exact",
    "  normalised chain was detected in, out of how many eligible donors,",
    "  with an exact binomial interval, optionally split by a target HLA",
    "  allele or a donor group.",
    "",
    "  It does not say: whether the receptor recognises any antigen, whether",
    "  it is tumour-reactive or a bystander, or whether it is safe. Detection",
    "  in healthy donors is an observation. Commonness is not proof of",
    "  irrelevance and rarity is not proof of specificity.",
    "",
    "Files",
    "-----",
    "summary.csv     one row per assessed candidate, input order preserved.",
    "prevalence.csv  one row per candidate x cohort, whole-cohort denominator.",
    "strata.csv      one row per candidate x cohort x stratum (HLA carrier /",
    "                non-carrier, donor group), with that stratum's own",
    "                denominator.",
    "diagnostics.csv one row per input problem: row, query_id, field, code,",
    "                severity, message.",
    "provenance.json package and R versions, schema and rules versions, the",
    "                reference manifest with its checksum, the exact",
    "                arguments, source licences and UTC timestamps.",
    "",
    "Status codes (column 'status')",
    "------------------------------",
    "observed              detected in n_detected of n_eligible donors.",
    "zero_observed         not detected in an index proven to hold every",
    "                      observed chain for this scope. n_detected is 0.",
    "not_in_index          absent from a FILTERED index. This conflates zero",
    "                      donors with fewer donors than the selection",
    "                      threshold, so n_detected is NA, not 0. Read the",
    "                      cohort's selection_rule.",
    "unsupported_chain     the cohort does not index this chain.",
    "unsupported_identity  the cohort cannot answer at the identity level",
    "                      requested.",
    "no_eligible_donors    the stratum has no eligible donors; typically a",
    "                      target allele nobody in the cohort carries.",
    "",
    "0 versus NA",
    "-----------",
    "A 0 in n_detected means the reference looked and found nothing. An NA",
    "means the reference cannot answer. They are never interchangeable, and",
    "no file in this directory substitutes one for the other.",
    "",
    "n_excluded counts donors left out of a stratum's denominator because",
    "their status is unknown, for example untyped at the HLA locus. They are",
    "excluded, never counted as negative.",
    "",
    "Encoding is UTF-8. Missing values are written as the string NA."
  )
}
