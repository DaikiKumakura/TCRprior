RULES_VERSION <- "flags-0.1"

#' Screen candidate chains against a population reference
#'
#' Reports, for each candidate, how many reference donors the exact chain was
#' detected in, with the denominator and an exact binomial interval, plus
#' HLA-stratified and donor-group-stratified counts where the reference
#' supports them. A hit is an observation; absence from a filtered index is
#' reported as unknown. The function draws no conclusion about antigen
#' specificity, bystander status or safety, and computes no composite score.
#'
#' @param x a candidate data.frame, or the result of [validate_tcr()].
#' @param reference a `tcrprior_reference` from [load_reference()] or
#'   [demo_reference()].
#' @param conf_level two-sided confidence level for the intervals.
#' @param identity `"junction"` (default) or `"v_family"`. `v_family` is
#'   stricter and is only answered by a reference indexed at that level; there
#'   is no silent fallback.
#' @param cohorts restrict to these cohort ids; default is every cohort.
#' @param hla a single target class I or II allele applied to rows that do not
#'   carry one. A conflicting non-missing per-row value is an error, never
#'   silently overridden.
#' @param groups donor-group strata to evaluate, or `NULL` for all the
#'   reference defines.
#' @param invalid `"error"` (default) to stop on any fatal input problem, or
#'   `"drop"` to exclude those rows and record them in the diagnostics.
#' @return an object of class `tcrprior_result`: a list with `summary`,
#'   `prevalence`, `diagnostics` and `provenance`.
#' @examples
#' # A synthetic reference, so this runs offline and is not a real result.
#' ref <- load_reference(demo_reference())
#' x <- read_tcr(demo_candidates_path())
#' res <- assess_tcr(x, ref, cohorts = "syn_complete")
#' summary(res)
#'
#' # The same chain against the filtered cohort returns NA, not zero.
#' assess_tcr(x[2, ], ref, cohorts = "syn_filtered")$prevalence$status
#' close_reference(ref)
#' @export
assess_tcr <- function(x, reference, conf_level = 0.95,
                       identity = c("junction", "v_family"),
                       cohorts = NULL, hla = NULL, groups = NULL,
                       invalid = c("error", "drop")) {
  identity <- match.arg(identity)
  invalid <- match.arg(invalid)
  if (!inherits(reference, "tcrprior_reference")) {
    stop("reference must come from load_reference() or demo_reference().",
         call. = FALSE)
  }
  started <- Sys.time()
  v <- if (inherits(x, "tcrprior_input")) x else validate_tcr(x)
  dat <- v$data
  diag <- v$problems

  if (!is.null(hla)) {
    if (length(hla) != 1L) stop("hla must be a single allele.", call. = FALSE)
    nh <- normalise_hla(hla)
    if (nh$status != "ok") {
      stop("hla '", hla, "' is not a two-field class I/II allele name.",
           call. = FALSE)
    }
    conflict <- !is.na(dat$hla) & dat$hla != nh$allele
    if (any(conflict)) {
      stop("the hla argument ('", nh$allele, "') conflicts with per-row hla ",
           "values on row(s) ", paste(dat$row[conflict], collapse = ", "),
           ". TCRprior will not silently override a value you supplied.",
           call. = FALSE)
    }
    dat$hla[is.na(dat$hla)] <- nh$allele
  }

  fatal <- diag$row[diag$severity == "fatal"]
  if (length(fatal)) {
    if (invalid == "error") {
      stop(sprintf("%d row(s) have fatal input problems; see validate_tcr(x) ",
                   length(unique(fatal))),
           "for the details, or pass invalid = \"drop\" to exclude them.\n  ",
           paste(utils::head(unique(sprintf("row %d: %s", diag$row,
                                            diag$message))[diag$severity ==
                                                             "fatal"], 5),
                 collapse = "\n  "), call. = FALSE)
    }
    dropped <- unique(fatal)
    diag <- rbind(diag, data.frame(
      row = dropped, query_id = dat$query_id[match(dropped, dat$row)],
      field = NA_character_, code = "row_dropped", severity = "info",
      message = "row excluded from the analysis because invalid = \"drop\"",
      stringsAsFactors = FALSE))
    dat <- dat[!dat$row %in% dropped, , drop = FALSE]
  }
  if (!nrow(dat)) stop("no valid rows remain to assess.", call. = FALSE)

  co <- cohort_rows(reference, cohorts)
  if (!nrow(co)) stop("the reference defines no cohorts.", call. = FALSE)

  prev <- list()
  for (cid in co$cohort_id) {
    prev[[length(prev) + 1L]] <- prevalence_one_cohort(
      reference, dat, cid, identity = identity, conf_level = conf_level,
      groups = groups)
  }
  prevalence <- do.call(rbind, prev)
  rownames(prevalence) <- NULL

  summ <- build_summary(dat, prevalence, co)

  prov <- list(
    package_version = as.character(utils::packageVersion("TCRprior")),
    r_version = paste(R.version$major, R.version$minor, sep = "."),
    schema_version = SCHEMA_VERSION,
    rules_version = RULES_VERSION,
    reference_manifest = reference$manifest,
    arguments = list(conf_level = conf_level, identity = identity,
                     cohorts = if (is.null(cohorts)) "all" else cohorts,
                     hla = if (is.null(hla)) NA_character_ else hla,
                     groups = if (is.null(groups)) "all" else groups,
                     invalid = invalid),
    sources = reference$sources,
    n_input_rows = nrow(v$data), n_assessed_rows = nrow(dat),
    started_utc = format(started, tz = "UTC", "%Y-%m-%dT%H:%M:%SZ"),
    finished_utc = format(Sys.time(), tz = "UTC", "%Y-%m-%dT%H:%M:%SZ")
  )

  structure(list(summary = summ, prevalence = prevalence,
                 diagnostics = diag, provenance = prov,
                 cohorts = co),
            class = "tcrprior_result")
}

#' @keywords internal
build_summary <- function(dat, prevalence, co) {
  all_rows <- prevalence[prevalence$stratum_type == "all", , drop = FALSE]
  n_av <- nrow(co)
  out <- data.frame(
    query_id = dat$query_id, junction_aa = dat$junction_aa, chain = dat$chain,
    v_gene = dat$v_gene_raw, v_family = dat$v_family, hla = dat$hla,
    receptor_id = dat$receptor_id, pairing = dat$pairing,
    label = dat$label, stringsAsFactors = FALSE)
  out$n_cohorts_available <- n_av

  # Index by query once; a linear scan per query is quadratic in the number of
  # candidates.
  rows_by_q <- if (nrow(all_rows))
    split(seq_len(nrow(all_rows)), all_rows$query_id) else list()
  idx_of_q <- function(q) {
    i <- rows_by_q[[q]]
    if (is.null(i)) integer(0) else i
  }
  pick <- function(qid, col) {
    i <- idx_of_q(qid)
    if (!length(i)) return(NA)
    o <- i[all_rows$status[i] == "observed"]
    if (length(o)) all_rows[[col]][o[which.max(all_rows$n_detected[o])]]
    else all_rows[[col]][i[1]]
  }
  out$population_status <- vapply(out$query_id, function(q) {
    i <- idx_of_q(q)
    if (!length(i)) return(NA_character_)
    st <- all_rows$status[i]
    if (any(st == "observed")) "observed"
    else if (any(st == "zero_observed")) "zero_observed"
    else st[1]
  }, character(1), USE.NAMES = FALSE)

  # A primary cohort is only named when there is exactly one, so the output can
  # never be made to look better by silently choosing the kindest cohort.
  single <- nrow(co) == 1L
  out$primary_cohort_id <- if (single) co$cohort_id else NA_character_
  for (col in c("n_detected", "n_eligible", "detection_rate", "ci_low",
                "ci_high")) {
    out[[col]] <- if (single)
      vapply(out$query_id, function(q) as.numeric(pick(q, col)), numeric(1),
             USE.NAMES = FALSE) else NA_real_
  }
  out$n_detected <- as.integer(out$n_detected)
  out$n_eligible <- as.integer(out$n_eligible)

  strat <- prevalence[prevalence$stratum_type != "all" &
                        prevalence$status == "observed", , drop = FALSE]
  strat_by_q <- if (nrow(strat))
    split(strat$stratum_type, strat$query_id) else list()
  out$flags <- vapply(out$query_id, function(q) {
    f <- character(0)
    i <- idx_of_q(q)
    st <- all_rows$status[i]
    if (any(st == "observed")) f <- c(f, "detected_in_reference_population")
    if (any(st == "not_in_index")) f <- c(f, "not_in_reference_index")
    if (any(all_rows$coverage_mode[i] == "filtered_index")) {
      f <- c(f, "reference_coverage_limited")
    }
    s <- strat_by_q[[q]]
    if (any(s == "hla")) f <- c(f, "hla_stratified_detection")
    if (any(s == "group")) f <- c(f, "group_stratified_detection")
    paste(f, collapse = ";")
  }, character(1), USE.NAMES = FALSE)

  out$next_evidence <- vapply(out$population_status, function(s) {
    switch(as.character(s),
           observed = paste("Chain is detected in healthy reference donors;",
                            "read n_detected/n_eligible before committing",
                            "assay resources, and confirm pairing and",
                            "autologous-tumour reactivity experimentally."),
           zero_observed = paste("Not detected in a complete observed index;",
                                 "read the interval, which can still be wide."),
           not_in_index = paste("Absent from a filtered index, so the",
                                "reference says nothing about this chain;",
                                "proceed on your own evidence."),
           unsupported_chain = "Reference does not cover this chain.",
           unsupported_identity = "Reference cannot answer at this identity level.",
           "No population information available.")
  }, character(1), USE.NAMES = FALSE)

  out$is_synthetic <- any(co$is_synthetic == 1L)
  rownames(out) <- NULL
  out
}
