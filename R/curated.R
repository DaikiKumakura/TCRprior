CURATED_SCHEMA_VERSION <- "1"

#' Oncoviral source organisms
#'
#' A receptor specific to an oncoviral antigen inside a tumour driven by that
#' virus is on-target, not a bystander, so these are classified with tumour
#' antigens rather than with the non-tumour ones. The list is deliberately
#' short and explicit; it is the same list used to build the pre-registered
#' query set in `tools/build_query_set.py` and is not extended silently.
#'
#' @return a character vector of lower-case substrings matched against the
#'   source organism name.
#' @export
oncovirus_patterns <- function() {
  c("papilloma", "merkel cell polyoma", "t-cell leukemia virus",
    "t cell leukemia virus")
}

#' Classify a curated antigen's source
#'
#' Pre-registered rule (MEMO revision 0.4 item 5): a human source organism is
#' a self or tumour antigen, an oncoviral source is tumour-associated, any
#' other named organism is non-tumour, and a blank is unknown. Unknown is
#' never folded into either class.
#'
#' @param organism character vector of source organism names.
#' @return a character vector of `tumour`, `non_tumour` or `unknown`.
#' @export
classify_antigen_source <- function(organism) {
  o <- tolower(trimws(ifelse(is.na(organism), "", organism)))
  out <- rep("non_tumour", length(o))
  out[!nzchar(o)] <- "unknown"
  onco <- Reduce(`|`, lapply(oncovirus_patterns(),
                             function(p) grepl(p, o, fixed = TRUE)),
                 init = rep(FALSE, length(o)))
  out[grepl("homo sapiens", o, fixed = TRUE)] <- "tumour"
  out[onco] <- "tumour"
  out[!nzchar(o)] <- "unknown"
  out
}

#' @keywords internal
curated_sql <- c(
  "CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT NOT NULL);",
  "CREATE TABLE sources (
     source_id TEXT PRIMARY KEY, name TEXT NOT NULL, version TEXT,
     license TEXT, commercial_use TEXT, redistribution TEXT, notes TEXT);",
  "CREATE TABLE records (
     record_id INTEGER PRIMARY KEY, source_id TEXT NOT NULL,
     receptor_id TEXT, chain TEXT NOT NULL, junction_aa TEXT NOT NULL,
     v_call TEXT, v_family TEXT, epitope TEXT, source_molecule TEXT,
     source_organism TEXT, antigen_class TEXT NOT NULL, mhc TEXT,
     is_synthetic INTEGER NOT NULL DEFAULT 0);"
)

#' @keywords internal
curated_index_sql <- c(
  "CREATE INDEX IF NOT EXISTS rec_junction ON records (chain, junction_aa);"
)

#' Build a curated antigen evidence store
#'
#' Indexes curated receptor-to-antigen records so a candidate chain can be
#' looked up locally. The store holds what a record says; it assigns no
#' specificity and computes no score (MEMO revision 0.4 item 1).
#'
#' @param path directory to create.
#' @param records data.frame with `chain`, `junction_aa` and optionally
#'   `receptor_id`, `v_call`, `epitope`, `source_molecule`, `source_organism`,
#'   `mhc`. `antigen_class` is derived with [classify_antigen_source()] unless
#'   supplied.
#' @param sources data.frame with at least `source_id` and `name`. Rights
#'   fields default to `unknown`, never to something permissive.
#' @param is_synthetic mark every record synthetic.
#' @param overwrite replace an existing directory.
#' @return `path`, invisibly.
#' @export
build_curated <- function(path, records, sources, is_synthetic = FALSE,
                          overwrite = FALSE) {
  stopifnot(is.data.frame(records), is.data.frame(sources))
  miss <- setdiff(c("chain", "junction_aa"), names(records))
  if (length(miss)) {
    stop("records is missing required column(s): ",
         paste(miss, collapse = ", "), call. = FALSE)
  }
  if (dir.exists(path)) {
    if (!overwrite) stop("directory already exists: ", path, call. = FALSE)
    unlink(path, recursive = TRUE)
  }
  dir.create(path, recursive = TRUE)
  db_final <- file.path(path, "curated.sqlite")
  db_tmp <- paste0(db_final, ".building")
  con <- DBI::dbConnect(RSQLite::SQLite(), db_tmp)
  on.exit(try(DBI::dbDisconnect(con), silent = TRUE), add = TRUE)
  for (s in curated_sql) DBI::dbExecute(con, s)

  src <- sources
  for (f in c("version", "license", "commercial_use", "redistribution",
              "notes")) {
    if (!f %in% names(src)) src[[f]] <- "unknown"
    src[[f]][is.na(src[[f]])] <- "unknown"
  }
  DBI::dbWriteTable(con, "sources", src[, c(
    "source_id", "name", "version", "license", "commercial_use",
    "redistribution", "notes")], append = TRUE)

  r <- records
  if (!"source_id" %in% names(r)) r$source_id <- src$source_id[1]
  unknown_src <- setdiff(unique(r$source_id), src$source_id)
  if (length(unknown_src)) {
    stop("records name source_id(s) absent from sources: ",
         paste(unknown_src, collapse = ", "), call. = FALSE)
  }
  for (f in c("receptor_id", "v_call", "epitope", "source_molecule",
              "source_organism", "mhc")) {
    if (!f %in% names(r)) r[[f]] <- NA_character_
  }
  r$junction_aa <- normalise_junction(r$junction_aa)
  r$chain <- normalise_chain(r$chain)
  if (anyNA(r$chain)) {
    stop("records have an unrecognised chain on row ",
         which(is.na(r$chain))[1], call. = FALSE)
  }
  bad <- classify_junction(r$junction_aa) != "ok"
  if (any(bad)) {
    stop(sum(bad), " record junction(s) are not valid amino-acid strings; ",
         "first is row ", which(bad)[1], " ('", r$junction_aa[which(bad)[1]],
         "'). Fix the ingest rather than storing an unusable key.",
         call. = FALSE)
  }
  if (!"v_family" %in% names(r)) r$v_family <- v_family_of(r$v_call)$v_family
  if (!"antigen_class" %in% names(r)) {
    r$antigen_class <- classify_antigen_source(r$source_organism)
  }
  r$is_synthetic <- as.integer(isTRUE(is_synthetic))
  r$record_id <- seq_len(nrow(r))
  DBI::dbWriteTable(con, "records", r[, c(
    "record_id", "source_id", "receptor_id", "chain", "junction_aa", "v_call",
    "v_family", "epitope", "source_molecule", "source_organism",
    "antigen_class", "mhc", "is_synthetic")], append = TRUE)
  for (s in curated_index_sql) DBI::dbExecute(con, s)
  DBI::dbWriteTable(con, "meta", data.frame(
    key = c("schema_version", "built_utc", "is_synthetic", "n_records"),
    value = c(CURATED_SCHEMA_VERSION,
              format(Sys.time(), tz = "UTC", "%Y-%m-%dT%H:%M:%SZ"),
              as.character(isTRUE(is_synthetic)), as.character(nrow(r))),
    stringsAsFactors = FALSE), append = TRUE)
  DBI::dbExecute(con, "ANALYZE;")
  DBI::dbDisconnect(con)
  on.exit()
  file.rename(db_tmp, db_final)

  jsonlite::write_json(list(
    schema_version = CURATED_SCHEMA_VERSION,
    package_version = as.character(utils::packageVersion("TCRprior")),
    built_utc = format(Sys.time(), tz = "UTC", "%Y-%m-%dT%H:%M:%SZ"),
    is_synthetic = isTRUE(is_synthetic),
    n_records = nrow(r),
    sqlite_sha256 = digest::digest(db_final, algo = "sha256", file = TRUE),
    sources = src[, c("source_id", "name", "version", "license",
                      "commercial_use", "redistribution")]),
    file.path(path, "manifest.json"), auto_unbox = TRUE, pretty = TRUE)
  invisible(path)
}

#' Open a curated antigen evidence store
#'
#' @param path a directory made by [build_curated()].
#' @return an object of class `tcrprior_curated`.
#' @export
load_curated <- function(path) {
  db <- file.path(path, "curated.sqlite")
  if (!file.exists(db)) {
    stop("no curated.sqlite in ", path,
         ". Build one with build_curated(), or see ",
         "data-raw/ingest_iedb.R to index a local IEDB export.",
         call. = FALSE)
  }
  con <- DBI::dbConnect(RSQLite::SQLite(), db, flags = RSQLite::SQLITE_RO)
  meta <- DBI::dbGetQuery(con, "SELECT key, value FROM meta")
  got <- meta$value[meta$key == "schema_version"]
  if (!length(got) || got != CURATED_SCHEMA_VERSION) {
    DBI::dbDisconnect(con)
    stop("curated store schema version is '",
         if (length(got)) got else "(missing)", "' but this TCRprior expects '",
         CURATED_SCHEMA_VERSION, "'. Rebuild it; no migration is attempted.",
         call. = FALSE)
  }
  mf <- file.path(path, "manifest.json")
  structure(list(
    path = normalizePath(path), con = con,
    sources = DBI::dbGetQuery(con, "SELECT * FROM sources"),
    n_records = as.integer(meta$value[meta$key == "n_records"]),
    is_synthetic = identical(meta$value[meta$key == "is_synthetic"], "TRUE"),
    manifest = if (file.exists(mf))
      jsonlite::read_json(mf, simplifyVector = TRUE) else NULL),
    class = "tcrprior_curated")
}

#' @export
print.tcrprior_curated <- function(x, ...) {
  cat("<tcrprior_curated>", x$path, "\n")
  if (x$is_synthetic) {
    cat("  *** SYNTHETIC records - not for any real analysis ***\n")
  }
  cat(sprintf("  %d record(s)\n", x$n_records))
  for (i in seq_len(nrow(x$sources))) {
    s <- x$sources[i, ]
    cat(sprintf("    %s (%s) license=%s redistribution=%s commercial_use=%s\n",
                s$source_id, s$version, s$license, s$redistribution,
                s$commercial_use))
  }
  cat("  A record states what was reported. It is not an assertion that a\n",
      "  candidate receptor recognises that epitope.\n", sep = "")
  invisible(x)
}

#' Close a curated antigen evidence store
#'
#' @param x a `tcrprior_curated` from [load_curated()].
#' @return `NULL`, invisibly.
#' @export
close_curated <- function(x) {
  if (inherits(x, "tcrprior_curated")) try(DBI::dbDisconnect(x$con),
                                           silent = TRUE)
  invisible(NULL)
}

#' Look up curated antigen records for candidate chains
#'
#' Reports the records that exist for each candidate, at junction identity,
#' with the V-family concordance of each hit. It asserts nothing about what a
#' candidate recognises, resolves no conflict between records, and ranks
#' nothing: `Assay / Type` is uniform across IEDB, so no evidence-quality
#' ordering is available and inventing one would be fabrication
#' (MEMO revision 0.4 items 1-3).
#'
#' @param x a candidate data.frame, or the result of [validate_tcr()].
#' @param curated a `tcrprior_curated` from [load_curated()].
#' @param invalid `"error"` or `"drop"`, as in [assess_tcr()].
#' @return an object of class `tcrprior_curated_result` with `summary`,
#'   `records` and `provenance`.
#' @export
curated_evidence <- function(x, curated, invalid = c("error", "drop")) {
  invalid <- match.arg(invalid)
  if (!inherits(curated, "tcrprior_curated")) {
    stop("curated must come from load_curated().", call. = FALSE)
  }
  started <- Sys.time()
  v <- if (inherits(x, "tcrprior_input")) x else validate_tcr(x)
  dat <- v$data
  fatal <- unique(v$problems$row[v$problems$severity == "fatal"])
  if (length(fatal)) {
    if (invalid == "error") {
      stop(length(fatal), " row(s) have fatal input problems; see ",
           "validate_tcr(x), or pass invalid = \"drop\".", call. = FALSE)
    }
    dat <- dat[!dat$row %in% fatal, , drop = FALSE]
  }
  if (!nrow(dat)) stop("no valid rows remain to look up.", call. = FALSE)

  junctions <- unique(dat$junction_aa)
  BATCH <- 500L
  parts <- vector("list", ceiling(length(junctions) / BATCH))
  for (i in seq_along(parts)) {
    part <- junctions[seq(1L + (i - 1L) * BATCH,
                          min(i * BATCH, length(junctions)))]
    q <- paste0(
      "SELECT record_id, source_id, receptor_id, chain, junction_aa, v_call, ",
      "v_family, epitope, source_molecule, source_organism, antigen_class, ",
      "mhc FROM records WHERE junction_aa IN (",
      paste(rep("?", length(part)), collapse = ","), ")")
    parts[[i]] <- DBI::dbGetQuery(curated$con, q, params = as.list(part))
  }
  hits <- do.call(rbind, parts)
  if (is.null(hits)) hits <- data.frame()

  by_j <- if (nrow(hits)) split(seq_len(nrow(hits)), hits$junction_aa) else
    list()

  recs <- list()
  summ <- data.frame(
    query_id = dat$query_id, junction_aa = dat$junction_aa,
    chain = dat$chain, v_family = dat$v_family, label = dat$label,
    stringsAsFactors = FALSE)
  n <- nrow(dat)
  status <- character(n); n_rec <- integer(n); n_nt <- integer(n)
  n_tu <- integer(n); n_unk <- integer(n); n_conf <- integer(n)
  vfam_any <- rep(NA, n); flags <- character(n)

  for (i in seq_len(n)) {
    idx <- by_j[[dat$junction_aa[i]]]
    if (is.null(idx)) idx <- integer(0)
    # A beta candidate must not be answered by an alpha record.
    idx <- idx[hits$chain[idx] == dat$chain[i]]
    if (!length(idx)) {
      status[i] <- "no_curated_record"
      flags[i] <- "no_curated_record"
      next
    }
    h <- hits[idx, , drop = FALSE]
    h$query_id <- dat$query_id[i]
    qfam <- dat$v_family[i]
    h$v_family_match <- if (is.na(qfam)) NA
                        else !is.na(h$v_family) & h$v_family == qfam
    h$match_level <- "junction"
    recs[[length(recs) + 1L]] <- h

    status[i] <- "curated_record_found"
    n_rec[i] <- nrow(h)
    n_nt[i] <- sum(h$antigen_class == "non_tumour")
    n_tu[i] <- sum(h$antigen_class == "tumour")
    n_unk[i] <- sum(h$antigen_class == "unknown")
    orgs <- unique(h$source_organism[nzchar(ifelse(is.na(h$source_organism),
                                                   "", h$source_organism))])
    n_conf[i] <- length(orgs)
    # Three states, never two: concordant, discordant, or unknown. Treating an
    # unknown V-family as discordant would assert a mismatch that was never
    # observed, which is the 0-versus-NA error in another guise.
    vfam_any[i] <- if (all(is.na(h$v_family_match))) NA
                   else any(h$v_family_match, na.rm = TRUE)

    f <- character(0)
    if (n_nt[i] > 0L) f <- c(f, "curated_antigen_record")
    if (n_tu[i] > 0L) f <- c(f, "curated_tumour_antigen_record")
    if (n_unk[i] == n_rec[i]) f <- c(f, "curated_record_unclassified")
    if (length(orgs) > 1L) f <- c(f, "curated_annotation_conflicting")
    if (n_nt[i] > 0L && isFALSE(vfam_any[i])) {
      f <- c(f, "curated_v_family_discordant")
    }
    flags[i] <- paste(f, collapse = ";")
  }

  summ$curated_status <- status
  summ$n_records <- n_rec
  summ$n_non_tumour <- n_nt
  summ$n_tumour <- n_tu
  summ$n_unknown_class <- n_unk
  summ$n_distinct_source_organisms <- n_conf
  summ$any_v_family_concordant <- ifelse(n_rec == 0L, NA, vfam_any)
  summ$flags <- flags
  summ$interpretation <- vapply(seq_len(n), function(i) {
    if (status[i] == "no_curated_record") {
      paste("No curated record holds this chain. The curated reference is a",
            "record of what has been studied, not of what exists, so this",
            "says nothing about the receptor's specificity.")
    } else if (n_conf[i] > 1L) {
      paste("Records exist for", n_conf[i], "different source organisms, which",
            "cannot all be this receptor's specificity. Shown unresolved; no",
            "ranking is available.")
    } else {
      paste("A curated record reports this exact chain with the antigen",
            "shown. This is the record, not an assertion that this candidate",
            "recognises that epitope; a chain-only match does not establish",
            "specificity.")
    }
  }, character(1), USE.NAMES = FALSE)
  summ$is_synthetic <- curated$is_synthetic

  records <- if (length(recs)) do.call(rbind, recs) else
    data.frame(query_id = character(0), stringsAsFactors = FALSE)
  rownames(summ) <- NULL
  rownames(records) <- NULL

  structure(list(
    summary = summ, records = records,
    provenance = list(
      package_version = as.character(utils::packageVersion("TCRprior")),
      curated_schema_version = CURATED_SCHEMA_VERSION,
      status = "experimental",
      curated_manifest = curated$manifest,
      sources = curated$sources,
      n_input_rows = nrow(v$data), n_assessed_rows = nrow(dat),
      started_utc = format(started, tz = "UTC", "%Y-%m-%dT%H:%M:%SZ"),
      finished_utc = format(Sys.time(), tz = "UTC", "%Y-%m-%dT%H:%M:%SZ"))),
    class = "tcrprior_curated_result")
}

#' @export
print.tcrprior_curated_result <- function(x, ...) {
  s <- x$summary
  cat(sprintf("<tcrprior_curated_result> %d candidate(s)  [EXPERIMENTAL]\n",
              nrow(s)))
  if (isTRUE(s$is_synthetic[1])) {
    cat("  *** SYNTHETIC records - not a biological finding ***\n")
  }
  cat(sprintf("  with a curated record     %d\n",
              sum(s$curated_status == "curated_record_found")))
  cat(sprintf("  non-tumour antigen record %d\n", sum(s$n_non_tumour > 0)))
  cat(sprintf("  tumour antigen record     %d\n", sum(s$n_tumour > 0)))
  cat(sprintf("  conflicting annotations   %d\n",
              sum(s$n_distinct_source_organisms > 1)))
  cat("  A record is not a specificity. Absence of a record is not evidence\n",
      "  of absence: the curated reference records what has been studied.\n",
      sep = "")
  invisible(x)
}
