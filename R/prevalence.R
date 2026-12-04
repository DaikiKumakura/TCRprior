#' Clopper-Pearson exact binomial interval
#'
#' Agrees with `stats::binom.test()` by construction: both invert the exact
#' binomial test using beta quantiles. The boundary cases are explicit rather
#' than left to a quantile call.
#'
#' @param k integer vector of detections, `0 <= k <= n`.
#' @param n integer vector of eligible donors.
#' @param conf_level two-sided confidence level.
#' @return a data.frame with `ci_low` and `ci_high`; both `NA` when `n` is 0 or
#'   either argument is `NA`.
#' @examples
#' clopper_pearson(3, 10)
#' # 0 detections still has an upper bound, and it is not 0
#' clopper_pearson(0, 666)
#' @export
clopper_pearson <- function(k, n, conf_level = 0.95) {
  if (length(conf_level) != 1L || is.na(conf_level) ||
      conf_level <= 0 || conf_level >= 1) {
    stop("conf_level must be a single number strictly between 0 and 1.",
         call. = FALSE)
  }
  k <- as.numeric(k); n <- as.numeric(n)
  if (length(k) != length(n)) stop("k and n must have the same length.",
                                   call. = FALSE)
  bad <- !is.na(k) & !is.na(n) & (k < 0 | n < 0 | k > n)
  if (any(bad)) stop("need 0 <= k <= n; offending index: ",
                     paste(which(bad), collapse = ", "), call. = FALSE)
  alpha <- 1 - conf_level
  lo <- rep(NA_real_, length(k)); hi <- rep(NA_real_, length(k))
  use <- !is.na(k) & !is.na(n) & n > 0
  lo[use] <- ifelse(k[use] == 0, 0,
                    stats::qbeta(alpha / 2, k[use], n[use] - k[use] + 1))
  hi[use] <- ifelse(k[use] == n[use], 1,
                    stats::qbeta(1 - alpha / 2, k[use] + 1, n[use] - k[use]))
  data.frame(ci_low = lo, ci_high = hi)
}

#' One-sided upper bound when nothing was detected
#'
#' `1 - alpha^(1/n)`, computed as `-expm1(log(alpha)/n)` for numerical
#' stability. This is a different quantity from the upper end of the two-sided
#' interval and must be reported in its own column, never substituted for it.
#'
#' @param n integer vector of eligible donors.
#' @param conf_level one-sided confidence level.
#' @return numeric vector.
#' @examples
#' # with 666 donors and no detection, prevalence could still be ~0.45%
#' zero_upper_one_sided(666)
#' @export
zero_upper_one_sided <- function(n, conf_level = 0.95) {
  n <- as.numeric(n)
  out <- rep(NA_real_, length(n))
  use <- !is.na(n) & n > 0
  out[use] <- -expm1(log(1 - conf_level) / n[use])
  out
}

#' @keywords internal
cohort_rows <- function(reference, cohorts = NULL) {
  co <- reference$cohorts
  if (!is.null(cohorts)) {
    unknown <- setdiff(cohorts, co$cohort_id)
    if (length(unknown)) {
      stop("unknown cohort_id: ", paste(unknown, collapse = ", "),
           ". Available: ", paste(co$cohort_id, collapse = ", "), call. = FALSE)
    }
    co <- co[co$cohort_id %in% cohorts, , drop = FALSE]
  }
  co
}

#' @keywords internal
lookup_observations <- function(reference, cohort_id, chain, junctions) {
  if (!length(junctions)) {
    return(data.frame(junction_aa = character(0), v_family = character(0),
                      n_detected = integer(0), donor_set = character(0),
                      stringsAsFactors = FALSE))
  }
  # Always parameterised: user sequences are never pasted into SQL. Chunked,
  # because SQLite caps bound parameters per statement (999 in older builds)
  # and a real query set runs to thousands of chains.
  con <- reference$con
  BATCH <- 500L
  out <- vector("list", ceiling(length(junctions) / BATCH))
  for (i in seq_along(out)) {
    part <- junctions[seq(1L + (i - 1L) * BATCH,
                          min(i * BATCH, length(junctions)))]
    q <- paste0(
      "SELECT junction_aa, v_family, n_detected, donor_set FROM observations ",
      "WHERE cohort_id = ? AND chain = ? AND junction_aa IN (",
      paste(rep("?", length(part)), collapse = ","), ")")
    out[[i]] <- DBI::dbGetQuery(con, q, params = c(list(cohort_id, chain),
                                                   as.list(part)))
  }
  do.call(rbind, out)
}

#' Donor detection frequency for a set of chains in one cohort
#'
#' @param reference a `tcrprior_reference`.
#' @param queries data.frame with `query_id`, `junction_aa`, `chain` and
#'   optionally `v_family` and `hla`.
#' @param cohort_id a single cohort.
#' @param identity `"junction"` or `"v_family"`. A `v_family` reference serves
#'   a junction-only query by taking the union of donors across V-families,
#'   which is exact because the donor set is stored per row.
#' @param conf_level two-sided confidence level.
#' @param groups character vector of donor-group strata to evaluate, or `NULL`
#'   for all groups the cohort defines.
#' @return a long data.frame, one row per query and stratum.
#' @keywords internal
prevalence_one_cohort <- function(reference, queries, cohort_id,
                                  identity = c("junction", "v_family"),
                                  conf_level = 0.95, groups = NULL) {
  identity <- match.arg(identity)
  co <- reference$cohorts[reference$cohorts$cohort_id == cohort_id, ]
  N <- co$n_eligible
  st <- DBI::dbGetQuery(
    reference$con,
    "SELECT * FROM strata WHERE cohort_id = ?", params = list(cohort_id))

  base <- data.frame(
    query_id = queries$query_id, junction_aa = queries$junction_aa,
    chain = queries$chain, cohort_id = cohort_id,
    identity_level = identity, coverage_mode = co$coverage_mode,
    selection_rule = co$selection_rule, tissue = co$tissue, assay = co$assay,
    source_id = co$source_id, version = co$version,
    is_synthetic = as.logical(co$is_synthetic),
    stringsAsFactors = FALSE)

  unsupported_chain <- base$chain != co$chain
  unsupported_identity <- identity == "v_family" &&
    co$identity_level != "v_family"

  wanted <- unique(queries$junction_aa[!unsupported_chain])
  hits <- lookup_observations(reference, cohort_id, co$chain, wanted)

  out <- list()
  absent_status <- if (co$coverage_mode == "complete_observed") "zero_observed"
                   else "not_in_index"

  # Index the matched rows once. Scanning `hits` per query turns a few
  # thousand candidates into tens of millions of data.frame subsettings, which
  # dominated the runtime on the 11-million-row reference.
  by_j <- if (nrow(hits)) split(seq_len(nrow(hits)), hits$junction_aa) else
    list()

  for (i in seq_len(nrow(queries))) {
    j <- queries$junction_aa[i]
    idx <- by_j[[j]]
    if (is.null(idx)) idx <- integer(0)
    if (identity == "v_family" && length(idx)) {
      fam <- queries$v_family[i]
      idx <- if (is.na(fam)) integer(0)
             else idx[!is.na(hits$v_family[idx]) &
                        hits$v_family[idx] == fam]
    }
    donors <- if (length(idx)) sort(unique(unlist(
      lapply(hits$donor_set[idx], decode_donor_set),
      use.names = FALSE))) else integer(0)
    k <- length(donors)

    if (unsupported_chain[i]) {
      status <- "unsupported_chain"; k <- NA_integer_; n <- NA_integer_
    } else if (unsupported_identity) {
      status <- "unsupported_identity"; k <- NA_integer_; n <- NA_integer_
    } else if (identity == "v_family" && is.na(queries$v_family[i])) {
      status <- "unsupported_identity"; k <- NA_integer_; n <- NA_integer_
    } else if (N == 0L) {
      status <- "no_eligible_donors"; k <- NA_integer_; n <- 0L
    } else if (k == 0L) {
      status <- absent_status
      n <- N
      if (status == "not_in_index") k <- NA_integer_
    } else {
      status <- "observed"; n <- N
    }
    out[[length(out) + 1L]] <- make_prev_row(
      base[i, ], "all", "all_eligible_donors", k, n, conf_level, status)

    if (status %in% c("observed", "zero_observed") && nrow(st)) {
      use <- st
      qhla <- if ("hla" %in% names(queries)) queries$hla[i] else NA_character_
      for (s in seq_len(nrow(use))) {
        sr <- use[s, ]
        if (sr$stratum_type == "hla" &&
            (is.na(qhla) || sr$stratum_value != qhla)) next
        if (sr$stratum_type == "group" && !is.null(groups) &&
            !(sr$stratum_value %in% groups)) next
        pos <- decode_donor_set(sr$positive_set)
        neg <- decode_donor_set(sr$negative_set)
        for (side in c("positive", "negative")) {
          dset <- if (side == "positive") pos else neg
          nn <- length(dset)
          kk <- length(intersect(donors, dset))
          if (status == "not_in_index") kk <- NA_integer_
          sstat <- if (nn == 0L) "no_eligible_donors" else status
          out[[length(out) + 1L]] <- make_prev_row(
            base[i, ], sr$stratum_type,
            sprintf("%s:%s", sr$stratum_value, side),
            if (nn == 0L) NA_integer_ else kk,
            nn, conf_level, sstat, n_excluded = sr$n_unknown)
        }
      }
    }
  }
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  res
}

#' @keywords internal
make_prev_row <- function(base_row, stratum_type, stratum_value, k, n,
                          conf_level, status, n_excluded = 0L) {
  ci <- clopper_pearson(k, n, conf_level)
  rate <- if (is.na(k) || is.na(n) || n == 0L) NA_real_ else k / n
  one_sided <- if (!is.na(k) && !is.na(n) && k == 0L && n > 0L)
    zero_upper_one_sided(n, conf_level) else NA_real_
  interp <- switch(
    status,
    observed = if (base_row$coverage_mode == "filtered_index")
      paste("Descriptive interval for detection under this index's sampling",
            "and selection scheme; it is conditioned on the selection rule and",
            "is not unconditional post-selection inference, and not an",
            "estimate of true biological prevalence.")
    else paste("Uncertainty for observed detection under this cohort's",
               "sampling scheme, not true biological prevalence."),
    zero_observed = paste("No detection in a complete observed index;",
                          "interval covers the sampling uncertainty only."),
    not_in_index = paste("Absent from a filtered index: this conflates zero",
                         "donors with fewer donors than the selection",
                         "threshold, so K and the interval are unknown, not",
                         "zero."),
    unsupported_chain = "This cohort does not index this chain.",
    unsupported_identity = paste("This cohort cannot answer at the requested",
                                 "identity level."),
    no_eligible_donors = "No eligible donors in this stratum.",
    "")
  data.frame(
    base_row[, c("query_id", "junction_aa", "chain", "cohort_id")],
    stratum_type = stratum_type, stratum_value = stratum_value,
    identity_level = base_row$identity_level,
    n_detected = as.integer(k), n_eligible = as.integer(n),
    detection_rate = rate, ci_low = ci$ci_low, ci_high = ci$ci_high,
    ci_method = "Clopper-Pearson", conf_level = conf_level,
    one_sided_upper = one_sided, status = status,
    coverage_mode = base_row$coverage_mode,
    selection_rule = base_row$selection_rule,
    ci_interpretation = interp, n_excluded = as.integer(n_excluded),
    tissue = base_row$tissue, assay = base_row$assay,
    source_id = base_row$source_id, version = base_row$version,
    is_synthetic = base_row$is_synthetic,
    stringsAsFactors = FALSE)
}
