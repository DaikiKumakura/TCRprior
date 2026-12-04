#' Normalise a chain label to TRA or TRB
#'
#' @param x character vector of chain labels.
#' @return character vector of `TRA`, `TRB`, or `NA_character_` for anything
#'   that is not a documented alias.
#' @keywords internal
normalise_chain <- function(x) {
  y <- toupper(trimws(as.character(x)))
  out <- rep(NA_character_, length(y))
  out[y %in% c("TRA", "ALPHA", "TCRA", "A", "TRA_LOCUS")] <- "TRA"
  out[y %in% c("TRB", "BETA", "TCRB", "B", "TRB_LOCUS")] <- "TRB"
  out
}

AA_ALPHABET <- c("A", "C", "D", "E", "F", "G", "H", "I", "K", "L",
                 "M", "N", "P", "Q", "R", "S", "T", "V", "W", "Y")

#' Normalise an amino-acid junction
#'
#' Upper-cases and strips surrounding whitespace. Does not trim, extend or
#' translate: a sequence that is not already an anchor-inclusive amino-acid
#' junction is a validation error, not something to repair.
#'
#' @param x character vector.
#' @return character vector.
#' @keywords internal
normalise_junction <- function(x) {
  toupper(trimws(as.character(x)))
}

#' Classify a junction string
#'
#' @param x character vector of already-normalised junctions.
#' @return character vector of `ok`, `empty`, `internal_whitespace`,
#'   `nucleotide_like` or `bad_alphabet`.
#' @keywords internal
classify_junction <- function(x) {
  out <- rep("ok", length(x))
  out[is.na(x) | x == ""] <- "empty"
  idx <- out == "ok"
  out[idx & grepl("[[:space:]]", x)] <- "internal_whitespace"
  idx <- out == "ok"
  # A pure ACGT string is ambiguous: it is valid as amino acids and valid as
  # nucleotides. Flag it rather than guessing or translating.
  out[idx & grepl("^[ACGT]+$", x) & nchar(x) >= 9] <- "nucleotide_like"
  idx <- out == "ok"
  bad <- vapply(
    x[idx],
    function(s) any(!(strsplit(s, "", fixed = TRUE)[[1]] %in% AA_ALPHABET)),
    logical(1), USE.NAMES = FALSE
  )
  out[which(idx)[bad]] <- "bad_alphabet"
  out
}

#' Map a TRBV call to a V-gene family label
#'
#' The DeWitt reference keys clonotypes by CDR3 plus V-gene *family*:
#' `TRBV6-4*01` is reduced to `TRBV06`, written here as `V06`. IEDB mixes IMGT
#' (`TRBV7-9*01`) and Adaptive (`TCRBV6-5*01`) spellings in the same column, so
#' both are accepted.
#'
#' @param x character vector of raw V-gene calls; `NA` or `""` means unknown.
#' @return a data.frame with columns `v_family` (or `NA`) and `status`, one of
#'   `ok`, `missing`, `unparsed` or `ambiguous`. A call naming genes from more
#'   than one family is ambiguous and is never resolved by taking the first.
#' @keywords internal
v_family_of <- function(x) {
  x <- as.character(x)
  fam <- rep(NA_character_, length(x))
  status <- rep("missing", length(x))
  for (i in seq_along(x)) {
    s <- x[i]
    if (is.na(s) || !nzchar(trimws(s))) next
    m <- regmatches(s, gregexpr("T[Cc]?RBV([0-9]+)", s))[[1]]
    if (!length(m)) {
      status[i] <- "unparsed"
      next
    }
    nums <- as.integer(sub("^T[Cc]?RBV", "", m))
    fams <- unique(sprintf("V%02d", nums))
    if (length(fams) > 1L) {
      status[i] <- "ambiguous"
    } else {
      fam[i] <- fams
      status[i] <- "ok"
    }
  }
  data.frame(v_family = fam, status = status, stringsAsFactors = FALSE)
}

#' Normalise an HLA class I or II allele name
#'
#' Produces a two-field name with the `HLA-` prefix when the input already
#' carries at least two fields. Lower-resolution input (`A2`, `A*02`) is
#' returned with status `low_resolution` and is never promoted to a specific
#' allele; expression suffixes (`N`, `L`, `Q`, `S`) are preserved.
#'
#' @param x character vector.
#' @return a data.frame with `allele`, `locus` and `status` (`ok`,
#'   `low_resolution`, `unparsed` or `missing`).
#' @keywords internal
normalise_hla <- function(x) {
  x <- as.character(x)
  allele <- rep(NA_character_, length(x))
  locus <- rep(NA_character_, length(x))
  status <- rep("missing", length(x))
  for (i in seq_along(x)) {
    s <- trimws(x[i])
    if (is.na(s) || !nzchar(s)) next
    s <- sub("^HLA-", "", toupper(s))
    m <- regexec("^(A|B|C|DRB1|DRB3|DRB4|DRB5|DQA1|DQB1|DPA1|DPB1)\\*?([0-9]{2,3}):([0-9]{2,3})([NLQS]?)(:.*)?$", s)
    g <- regmatches(s, m)[[1]]
    if (length(g) >= 5) {
      locus[i] <- g[2]
      allele[i] <- sprintf("HLA-%s*%s:%s%s", g[2], g[3], g[4], g[5])
      status[i] <- "ok"
      next
    }
    if (grepl("^(A|B|C|DRB1|DQB1|DQA1|DPB1|DPA1)\\*?[0-9]+$", s)) {
      locus[i] <- sub("^([A-Z0-9]+?)\\*?[0-9]+$", "\\1", s)
      allele[i] <- paste0("HLA-", s)
      status[i] <- "low_resolution"
      next
    }
    status[i] <- "unparsed"
  }
  data.frame(allele = allele, locus = locus, status = status,
             stringsAsFactors = FALSE)
}
