SCHEMA_VERSION <- "1"

#' @keywords internal
ref_sql <- c(
  "CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT NOT NULL);",
  "CREATE TABLE sources (
     source_id TEXT PRIMARY KEY, name TEXT NOT NULL, version TEXT,
     url TEXT, doi TEXT, license TEXT, license_url TEXT,
     checksum_algo TEXT, checksum TEXT, retrieved_utc TEXT,
     commercial_use TEXT NOT NULL DEFAULT 'unknown',
     redistribution TEXT NOT NULL DEFAULT 'unknown', notes TEXT);",
  "CREATE TABLE cohorts (
     cohort_id TEXT PRIMARY KEY, source_id TEXT NOT NULL, label TEXT NOT NULL,
     species TEXT NOT NULL, tissue TEXT NOT NULL, assay TEXT NOT NULL,
     chain TEXT NOT NULL, identity_level TEXT NOT NULL,
     coverage_mode TEXT NOT NULL, selection_rule TEXT NOT NULL,
     version TEXT NOT NULL, n_donors INTEGER NOT NULL,
     n_eligible INTEGER NOT NULL, is_synthetic INTEGER NOT NULL DEFAULT 0,
     notes TEXT);",
  "CREATE TABLE donors (
     cohort_id TEXT NOT NULL, donor_id TEXT NOT NULL,
     donor_index INTEGER NOT NULL, eligible INTEGER NOT NULL,
     qc_reason TEXT, PRIMARY KEY (cohort_id, donor_id));",
  "CREATE TABLE observations (
     cohort_id TEXT NOT NULL, chain TEXT NOT NULL, v_family TEXT,
     junction_aa TEXT NOT NULL, n_detected INTEGER NOT NULL,
     donor_set TEXT NOT NULL);",
  "CREATE TABLE strata (
     cohort_id TEXT NOT NULL, stratum_type TEXT NOT NULL,
     stratum_value TEXT NOT NULL, n_positive INTEGER NOT NULL,
     n_negative INTEGER NOT NULL, n_unknown INTEGER NOT NULL,
     positive_set TEXT NOT NULL, negative_set TEXT NOT NULL,
     PRIMARY KEY (cohort_id, stratum_type, stratum_value));",
  NULL
)

# Built by finalize_reference(), after the rows are in: indexing an empty
# table and then inserting 11 million rows is far slower than the reverse.
ref_index_sql <- c(
  "CREATE INDEX IF NOT EXISTS obs_junction ON observations (cohort_id, chain, junction_aa);",
  "CREATE INDEX IF NOT EXISTS obs_vfam ON observations (cohort_id, chain, v_family, junction_aa);"
)

#' Encode and decode a donor set
#'
#' Donor sets are stored as space-separated donor indices, which is exactly the
#' representation the DeWitt occurrence matrix already uses, so building a
#' reference from it needs no numeric parsing. Index lists are parsed only for
#' the handful of rows a query actually matches.
#'
#' @param idx integer vector of 0-based donor indices.
#' @return a single string.
#' @keywords internal
encode_donor_set <- function(idx) paste(sort(unique(as.integer(idx))), collapse = " ")

#' @param s a string produced by [encode_donor_set()].
#' @return an integer vector.
#' @rdname encode_donor_set
#' @keywords internal
decode_donor_set <- function(s) {
  if (is.na(s) || !nzchar(s)) return(integer(0))
  as.integer(strsplit(s, " ", fixed = TRUE)[[1]])
}

#' Build a reference database
#'
#' @param path directory to create. The database is written to
#'   `reference.sqlite` with a `manifest.json` beside it.
#' @param cohorts data.frame, one row per cohort. Required columns:
#'   `cohort_id`, `source_id`, `label`, `species`, `tissue`, `assay`, `chain`,
#'   `identity_level` (`junction`, `v_family` or `junction_vj`),
#'   `coverage_mode` (`complete_observed`, `filtered_index` or
#'   `aggregate_only`), `selection_rule`, `version`.
#' @param donors data.frame with `cohort_id`, `donor_id` and optionally
#'   `eligible` (defaults to `TRUE`) and `qc_reason`. Donor indices are
#'   assigned in the order given, per cohort, unless `donor_index` is supplied.
#' @param observations data.frame with `cohort_id`, `donor_id`, `chain`,
#'   `junction_aa` and optionally `v_family` or `v_gene`. One row per
#'   observed donor/clonotype; repeated rows for the same donor collapse to one
#'   detection, so multiple samples from a donor cannot inflate K.
#' @param hla_calls optional data.frame with `cohort_id`, `donor_id`, `allele`
#'   and optionally `typing_status`. Donors with no call at a locus are counted
#'   as unknown for every allele of that locus, never as non-carriers.
#' @param groups optional data.frame with `cohort_id`, `donor_id`,
#'   `group_name` and `group_value` (`positive`, `negative`, or anything else,
#'   which counts as unknown), and optionally `stratum_type`: `"group"` (the
#'   default) or `"hla"`, the latter matched against a candidate's target
#'   allele. Donors in neither set are unknown and are excluded from that
#'   stratum's denominator, never counted as negative. Use this rather than
#'   `hla_calls` when the source gives you carrier and confirmed non-carrier
#'   sets directly, since per-allele typing coverage then needs no assumption
#'   about typing coverage at the locus.
#' @param sources data.frame with at least `source_id` and `name`; rights
#'   fields default to `unknown`.
#' @param is_synthetic mark every cohort as synthetic. Demo data must be
#'   labelled so it can never be mistaken for a real analysis.
#' @param overwrite replace an existing directory.
#' @return `path`, invisibly.
#' @export
build_reference <- function(path, cohorts, donors, observations,
                            hla_calls = NULL, groups = NULL, sources,
                            is_synthetic = FALSE, overwrite = FALSE) {
  stopifnot(is.data.frame(cohorts), is.data.frame(donors),
            is.null(observations) || is.data.frame(observations),
            is.data.frame(sources))
  need <- c("cohort_id", "source_id", "label", "species", "tissue", "assay",
            "chain", "identity_level", "coverage_mode", "selection_rule",
            "version")
  miss <- setdiff(need, names(cohorts))
  if (length(miss)) stop("cohorts is missing: ", paste(miss, collapse = ", "),
                         call. = FALSE)
  ok_id <- c("junction", "v_family", "junction_vj")
  if (!all(cohorts$identity_level %in% ok_id)) {
    stop("identity_level must be one of: ", paste(ok_id, collapse = ", "),
         call. = FALSE)
  }
  ok_cov <- c("complete_observed", "filtered_index", "aggregate_only")
  if (!all(cohorts$coverage_mode %in% ok_cov)) {
    stop("coverage_mode must be one of: ", paste(ok_cov, collapse = ", "),
         call. = FALSE)
  }
  if (dir.exists(path)) {
    if (!overwrite) stop("reference directory already exists: ", path,
                         " (pass overwrite = TRUE to replace it)", call. = FALSE)
    unlink(path, recursive = TRUE)
  }
  dir.create(path, recursive = TRUE)
  db_final <- file.path(path, "reference.sqlite")
  db_tmp <- paste0(db_final, ".building")

  con <- DBI::dbConnect(RSQLite::SQLite(), db_tmp)
  on.exit(try(DBI::dbDisconnect(con), silent = TRUE), add = TRUE)
  for (s in ref_sql) DBI::dbExecute(con, s)
  DBI::dbExecute(con, "PRAGMA journal_mode = OFF;")
  DBI::dbExecute(con, "PRAGMA synchronous = OFF;")

  DBI::dbWriteTable(con, "meta", data.frame(
    key = c("schema_version", "built_utc", "package_version"),
    value = c(SCHEMA_VERSION,
              format(Sys.time(), tz = "UTC", "%Y-%m-%dT%H:%M:%SZ"),
              as.character(utils::packageVersion("TCRprior"))),
    stringsAsFactors = FALSE), append = TRUE)

  src <- sources
  for (col in c("version", "url", "doi", "license", "license_url",
                "checksum_algo", "checksum", "retrieved_utc", "notes")) {
    if (!col %in% names(src)) src[[col]] <- NA_character_
  }
  for (col in c("commercial_use", "redistribution")) {
    if (!col %in% names(src)) src[[col]] <- "unknown"
  }
  DBI::dbWriteTable(con, "sources", src[, c(
    "source_id", "name", "version", "url", "doi", "license", "license_url",
    "checksum_algo", "checksum", "retrieved_utc", "commercial_use",
    "redistribution", "notes")], append = TRUE)

  d <- donors
  if (!"eligible" %in% names(d)) d$eligible <- TRUE
  if (!"qc_reason" %in% names(d)) d$qc_reason <- NA_character_
  if (!"donor_index" %in% names(d)) d$donor_index <- ave_index(d$cohort_id)
  d$eligible <- as.integer(as.logical(d$eligible))
  DBI::dbWriteTable(con, "donors", d[, c("cohort_id", "donor_id",
                                         "donor_index", "eligible",
                                         "qc_reason")], append = TRUE)

  key <- paste(d$cohort_id, d$donor_id, sep = "\r")
  idx_of <- stats::setNames(d$donor_index, key)

  co <- cohorts
  co$n_donors <- as.integer(table(d$cohort_id)[co$cohort_id])
  elig <- tapply(d$eligible, d$cohort_id, sum)
  co$n_eligible <- as.integer(elig[co$cohort_id])
  co$is_synthetic <- as.integer(isTRUE(is_synthetic))
  if (!"notes" %in% names(co)) co$notes <- NA_character_
  DBI::dbWriteTable(con, "cohorts", co[, c(
    "cohort_id", "source_id", "label", "species", "tissue", "assay", "chain",
    "identity_level", "coverage_mode", "selection_rule", "version",
    "n_donors", "n_eligible", "is_synthetic", "notes")], append = TRUE)

  o <- if (is.null(observations)) data.frame() else observations
  if (!nrow(o)) {
    # An empty reference is legitimate only as the starting point for
    # append_observations(); it cannot answer anything until rows arrive.
    message("build_reference(): no observations supplied; append them with ",
            "append_observations() and then call finalize_reference().")
  } else
  # Pre-aggregated input: one row per chain, with its donor set already
  # encoded as 0-based donor indices. This is the native form of the largest
  # real source (an 11-million-row occurrence matrix), where expanding to one
  # row per donor-chain pair would mean tens of millions of rows for no gain.
  if ("donor_set" %in% names(o) && !"donor_id" %in% names(o)) {
    obs <- prepare_observations(o, stats::setNames(co$n_donors, co$cohort_id))
    DBI::dbWriteTable(con, "observations", obs, append = TRUE)
  } else {
  if (!"v_family" %in% names(o)) {
    o$v_family <- if ("v_gene" %in% names(o)) v_family_of(o$v_gene)$v_family
                  else NA_character_
  }
  o$junction_aa <- normalise_junction(o$junction_aa)
  o$chain <- normalise_chain(o$chain)
  o$donor_index <- idx_of[paste(o$cohort_id, o$donor_id, sep = "\r")]
  if (anyNA(o$donor_index)) {
    bad <- unique(o$donor_id[is.na(o$donor_index)])
    stop("observations reference donors that are not in the donors table: ",
         paste(utils::head(bad, 5), collapse = ", "), call. = FALSE)
  }
  grp <- paste(o$cohort_id, o$chain, ifelse(is.na(o$v_family), "", o$v_family),
               o$junction_aa, sep = "\r")
  sets <- tapply(o$donor_index, grp, function(i) encode_donor_set(i))
  parts <- do.call(rbind, strsplit(names(sets), "\r", fixed = TRUE))
  obs <- data.frame(
    cohort_id = parts[, 1], chain = parts[, 2],
    v_family = ifelse(parts[, 3] == "", NA_character_, parts[, 3]),
    junction_aa = parts[, 4],
    n_detected = vapply(sets, function(s) length(decode_donor_set(s)),
                        integer(1), USE.NAMES = FALSE),
    donor_set = as.character(sets), stringsAsFactors = FALSE
  )
  DBI::dbWriteTable(con, "observations", obs, append = TRUE)
  }

  st <- list()
  if (!is.null(hla_calls) && nrow(hla_calls)) {
    h <- hla_calls
    norm <- normalise_hla(h$allele)
    h$allele_n <- norm$allele
    h$locus <- norm$locus
    h <- h[norm$status == "ok", , drop = FALSE]
    for (ch in unique(h$cohort_id)) {
      hh <- h[h$cohort_id == ch, , drop = FALSE]
      dd <- d[d$cohort_id == ch, , drop = FALSE]
      for (al in sort(unique(hh$allele_n))) {
        loc <- hh$locus[match(al, hh$allele_n)]
        typed <- unique(hh$donor_id[hh$locus == loc])
        carriers <- unique(hh$donor_id[hh$allele_n == al])
        noncarr <- setdiff(typed, carriers)
        unknown <- setdiff(dd$donor_id, typed)
        st[[length(st) + 1L]] <- data.frame(
          cohort_id = ch, stratum_type = "hla", stratum_value = al,
          n_positive = length(carriers), n_negative = length(noncarr),
          n_unknown = length(unknown),
          positive_set = encode_donor_set(idx_of[paste(ch, carriers, sep = "\r")]),
          negative_set = encode_donor_set(idx_of[paste(ch, noncarr, sep = "\r")]),
          stringsAsFactors = FALSE)
      }
    }
  }
  if (!is.null(groups) && nrow(groups)) {
    g <- groups
    # A stratum is a named pair of donor sets. `stratum_type` defaults to
    # "group"; "hla" makes the query layer match the stratum against the
    # candidate's target allele, which is the only difference between the two.
    if (!"stratum_type" %in% names(g)) g$stratum_type <- "group"
    if (!all(g$stratum_type %in% c("group", "hla"))) {
      stop("groups$stratum_type must be \"group\" or \"hla\"; got: ",
           paste(setdiff(unique(g$stratum_type), c("group", "hla")),
                 collapse = ", "), call. = FALSE)
    }
    # An HLA stratum is only queryable if its name normalises to the same
    # allele spelling a query does, so refuse rather than store a dead stratum.
    ih <- g$stratum_type == "hla"
    if (any(ih)) {
      nh <- normalise_hla(g$group_name[ih])
      if (any(nh$status != "ok")) {
        stop("these HLA stratum names are not two-field allele names, so no ",
             "query could ever match them: ",
             paste(unique(g$group_name[ih][nh$status != "ok"]),
                   collapse = ", "), call. = FALSE)
      }
      g$group_name[ih] <- nh$allele
    }
    for (ch in unique(g$cohort_id)) {
      gg <- g[g$cohort_id == ch, , drop = FALSE]
      dd <- d[d$cohort_id == ch, , drop = FALSE]
      keys <- unique(gg[, c("stratum_type", "group_name")])
      for (i in seq_len(nrow(keys))) {
        sub <- gg[gg$stratum_type == keys$stratum_type[i] &
                    gg$group_name == keys$group_name[i], , drop = FALSE]
        pos <- unique(sub$donor_id[sub$group_value %in% c("positive", "pos",
                                                          "TRUE", "1", "yes")])
        neg <- unique(sub$donor_id[sub$group_value %in% c("negative", "neg",
                                                          "FALSE", "0", "no")])
        # A donor declared both ways is a data error, not something to resolve
        # silently in favour of one side.
        both <- intersect(pos, neg)
        if (length(both)) {
          stop("donor(s) ", paste(utils::head(both, 5), collapse = ", "),
               " are listed as both positive and negative for ",
               keys$stratum_type[i], " '", keys$group_name[i], "'.",
               call. = FALSE)
        }
        unk <- setdiff(dd$donor_id, union(pos, neg))
        st[[length(st) + 1L]] <- data.frame(
          cohort_id = ch, stratum_type = keys$stratum_type[i],
          stratum_value = keys$group_name[i],
          n_positive = length(pos), n_negative = length(neg),
          n_unknown = length(unk),
          positive_set = encode_donor_set(idx_of[paste(ch, pos, sep = "\r")]),
          negative_set = encode_donor_set(idx_of[paste(ch, neg, sep = "\r")]),
          stringsAsFactors = FALSE)
      }
    }
  }
  if (length(st)) DBI::dbWriteTable(con, "strata", do.call(rbind, st),
                                    append = TRUE)
  DBI::dbExecute(con, "ANALYZE;")
  DBI::dbDisconnect(con)
  on.exit()

  file.rename(db_tmp, db_final)
  manifest <- list(
    schema_version = SCHEMA_VERSION,
    package_version = as.character(utils::packageVersion("TCRprior")),
    built_utc = format(Sys.time(), tz = "UTC", "%Y-%m-%dT%H:%M:%SZ"),
    is_synthetic = isTRUE(is_synthetic),
    sqlite_sha256 = digest::digest(db_final, algo = "sha256", file = TRUE),
    cohorts = co[, c("cohort_id", "label", "chain", "identity_level",
                     "coverage_mode", "selection_rule", "version",
                     "n_donors", "n_eligible")],
    sources = src[, c("source_id", "name", "version", "license",
                      "commercial_use", "redistribution")]
  )
  jsonlite::write_json(manifest, file.path(path, "manifest.json"),
                       auto_unbox = TRUE, pretty = TRUE)
  # Indexes and the checksum are stamped here, so a reference built in one
  # call needs no separate finalize step.
  finalize_reference(path)
  invisible(path)
}

#' Validate pre-aggregated observations
#'
#' @param o data.frame with `cohort_id`, `chain`, `junction_aa`, `donor_set`
#'   and optionally `v_family` and `n_detected`.
#' @param n_by_cohort named integer vector of donor counts per cohort.
#' @return the rows ready for the `observations` table.
#' @keywords internal
prepare_observations <- function(o, n_by_cohort) {
  need <- c("cohort_id", "chain", "junction_aa", "donor_set")
  miss <- setdiff(need, names(o))
  if (length(miss)) {
    stop("observations is missing required column(s): ",
         paste(miss, collapse = ", "), call. = FALSE)
  }
  if (!"v_family" %in% names(o)) o$v_family <- NA_character_
  o$junction_aa <- normalise_junction(o$junction_aa)
  o$chain <- normalise_chain(o$chain)
  if (anyNA(o$chain)) {
    stop("observations have an unrecognised chain on row ",
         which(is.na(o$chain))[1], call. = FALSE)
  }
  raw <- lapply(o$donor_set, decode_donor_set)
  sets <- lapply(raw, function(i) sort(unique(i)))
  k <- lengths(sets)
  # A donor index listed twice in one set means the upstream parser merged
  # something it should not have. Collapsing it silently would understate the
  # problem and leave n_detected disagreeing with the stored set.
  rep_i <- which(lengths(raw) != k)
  if (length(rep_i)) {
    stop("donor_set on row ", rep_i[1], " lists the same donor index more ",
         "than once (", o$donor_set[rep_i[1]], "). Each donor appears at ",
         "most once in a donor set; fix the source rather than deduplicating ",
         "here, since a repeated index usually means two samples from one ",
         "donor were not merged.", call. = FALSE)
  }
  if (any(k == 0L)) {
    stop("row(s) ", paste(utils::head(which(k == 0L), 5), collapse = ", "),
         " have an empty donor_set. An observation with no donor is not an ",
         "observation; omit the row instead.", call. = FALSE)
  }
  lim <- n_by_cohort[o$cohort_id]
  if (anyNA(lim)) {
    stop("observations name cohort(s) absent from the cohorts table: ",
         paste(unique(o$cohort_id[is.na(lim)]), collapse = ", "),
         call. = FALSE)
  }
  hi <- vapply(sets, max, numeric(1))
  lo <- vapply(sets, min, numeric(1))
  bad <- which(lo < 0 | hi >= lim)
  if (length(bad)) {
    stop("donor_set on row ", bad[1], " has an index outside 0..",
         lim[bad[1]] - 1L, " for cohort '", o$cohort_id[bad[1]],
         "'. Donor indices are 0-based positions into that cohort's donor ",
         "list.", call. = FALSE)
  }
  # If the caller supplied its own count, it must agree with the set; a silent
  # correction would hide a parser bug upstream.
  if ("n_detected" %in% names(o)) {
    mism <- which(as.integer(o$n_detected) != k)
    if (length(mism)) {
      stop("n_detected disagrees with donor_set on ", length(mism),
           " row(s); first is row ", mism[1], " (", o$n_detected[mism[1]],
           " declared, ", k[mism[1]], " in the set).", call. = FALSE)
    }
  }
  obs <- data.frame(
    cohort_id = o$cohort_id, chain = o$chain, v_family = o$v_family,
    junction_aa = o$junction_aa, n_detected = as.integer(k),
    donor_set = vapply(sets, encode_donor_set, character(1)),
    stringsAsFactors = FALSE)
  dup <- duplicated(obs[, c("cohort_id", "chain", "v_family", "junction_aa")])
  if (any(dup)) {
    stop(sum(dup), " duplicated (cohort, chain, v_family, junction) key(s) ",
         "in observations; merge their donor sets before calling.",
         call. = FALSE)
  }
  obs
}

#' Append pre-aggregated observations to a built reference
#'
#' For sources too large to hold in memory at once. Build the reference with
#' `observations = NULL`, append in chunks, then call [finalize_reference()],
#' which creates the query indexes and restamps the manifest checksum. A
#' reference is not fit to query until it has been finalized.
#'
#' Each chunk is validated exactly as [build_reference()] validates a whole
#' table, but duplicate keys can only be detected within a chunk; split the
#' source so a given chain appears in one chunk only.
#'
#' @param path a reference directory created by [build_reference()].
#' @param observations data.frame with `cohort_id`, `chain`, `junction_aa`,
#'   `donor_set` and optionally `v_family` and `n_detected`.
#' @return the number of rows appended, invisibly.
#' @export
append_observations <- function(path, observations) {
  db <- file.path(path, "reference.sqlite")
  if (!file.exists(db)) {
    stop("no reference.sqlite in ", path,
         "; create it with build_reference() first.", call. = FALSE)
  }
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  on.exit(try(DBI::dbDisconnect(con), silent = TRUE), add = TRUE)
  n_by_cohort <- DBI::dbGetQuery(con, "SELECT cohort_id, n_donors FROM cohorts")
  obs <- prepare_observations(
    observations, stats::setNames(n_by_cohort$n_donors, n_by_cohort$cohort_id))
  DBI::dbWriteTable(con, "observations", obs, append = TRUE)
  invisible(nrow(obs))
}

#' Finalize a reference after appending observations
#'
#' Creates the query indexes, runs `ANALYZE`, and rewrites `manifest.json` so
#' its `sqlite_sha256` matches the file as it now stands.
#'
#' Calling it again is safe and leaves the same indexes and statistics, but it
#' may change `sqlite_sha256`, because `ANALYZE` rewrites SQLite's statistics
#' pages. The checksum describes the file you have; it is not a reproducible
#' build identifier, and two independently built copies of the same reference
#' are not expected to share it.
#'
#' @param path a reference directory.
#' @return `path`, invisibly.
#' @export
finalize_reference <- function(path) {
  db <- file.path(path, "reference.sqlite")
  if (!file.exists(db)) {
    stop("no reference.sqlite in ", path, call. = FALSE)
  }
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  for (s in ref_index_sql) DBI::dbExecute(con, s)
  DBI::dbExecute(con, "ANALYZE;")
  n <- DBI::dbGetQuery(con, "SELECT COUNT(*) AS n FROM observations")$n
  DBI::dbDisconnect(con)

  mf <- file.path(path, "manifest.json")
  manifest <- if (file.exists(mf))
    jsonlite::read_json(mf, simplifyVector = TRUE) else list()
  manifest$schema_version <- SCHEMA_VERSION
  manifest$n_observations <- n
  manifest$finalized_utc <- format(Sys.time(), tz = "UTC",
                                   "%Y-%m-%dT%H:%M:%SZ")
  manifest$sqlite_sha256 <- digest::digest(db, algo = "sha256", file = TRUE)
  jsonlite::write_json(manifest, mf, auto_unbox = TRUE, pretty = TRUE)
  invisible(path)
}

#' @keywords internal
ave_index <- function(g) {
  out <- integer(length(g))
  for (lvl in unique(g)) {
    i <- which(g == lvl)
    out[i] <- seq_along(i) - 1L
  }
  out
}

#' Open a reference database
#'
#' The connection is read-only, so a query can never modify a pinned reference.
#'
#' @param path a directory produced by [build_reference()].
#' @return an object of class `tcrprior_reference`.
#' @export
load_reference <- function(path) {
  db <- file.path(path, "reference.sqlite")
  if (!file.exists(db)) {
    stop("no reference.sqlite in ", path,
         ". Build one with build_reference() or demo_reference().",
         call. = FALSE)
  }
  mf <- file.path(path, "manifest.json")
  manifest <- if (file.exists(mf)) jsonlite::read_json(mf, simplifyVector = TRUE)
              else list()
  con <- DBI::dbConnect(RSQLite::SQLite(), db, flags = RSQLite::SQLITE_RO)
  sv <- DBI::dbGetQuery(con, "SELECT value FROM meta WHERE key='schema_version'")
  if (!nrow(sv) || sv$value[1] != SCHEMA_VERSION) {
    DBI::dbDisconnect(con)
    stop("reference schema version is ",
         if (nrow(sv)) sv$value[1] else "absent",
         " but this package requires ", SCHEMA_VERSION,
         ". Rebuild the reference; TCRprior does not migrate untested schemas.",
         call. = FALSE)
  }
  cohorts <- DBI::dbGetQuery(con, "SELECT * FROM cohorts ORDER BY cohort_id")
  sources <- DBI::dbGetQuery(con, "SELECT * FROM sources ORDER BY source_id")
  structure(list(path = normalizePath(path), con = con, manifest = manifest,
                 cohorts = cohorts, sources = sources),
            class = "tcrprior_reference")
}

#' @export
print.tcrprior_reference <- function(x, ...) {
  cat("<tcrprior_reference>", x$path, "\n")
  if (any(x$cohorts$is_synthetic == 1L)) {
    cat("  *** SYNTHETIC reference - not for any real analysis ***\n")
  }
  for (i in seq_len(nrow(x$cohorts))) {
    r <- x$cohorts[i, ]
    cat(sprintf("  %-18s %s  chain=%s  identity=%s  coverage=%s  N=%d/%d\n",
                r$cohort_id, r$label, r$chain, r$identity_level,
                r$coverage_mode, r$n_eligible, r$n_donors))
    cat(sprintf("    %-16s selection: %s\n", "", r$selection_rule))
  }
  if (nrow(x$sources)) {
    cat("  sources:\n")
    for (i in seq_len(nrow(x$sources))) {
      s <- x$sources[i, ]
      cat(sprintf("    %s (%s) license=%s commercial_use=%s redistribution=%s\n",
                  s$source_id, s$version, s$license, s$commercial_use,
                  s$redistribution))
    }
  }
  invisible(x)
}

#' Close a reference
#' @param reference a `tcrprior_reference`.
#' @export
close_reference <- function(reference) {
  if (inherits(reference, "tcrprior_reference") &&
      DBI::dbIsValid(reference$con)) {
    DBI::dbDisconnect(reference$con)
  }
  invisible(NULL)
}

#' List reference directories in a cache
#' @param cache_dir directory to scan; defaults to the user cache.
#' @return a data.frame of `name` and `path`.
#' @export
list_references <- function(cache_dir = NULL) {
  if (is.null(cache_dir)) cache_dir <- tools::R_user_dir("TCRprior", "cache")
  if (!dir.exists(cache_dir)) {
    return(data.frame(name = character(0), path = character(0),
                      stringsAsFactors = FALSE))
  }
  dirs <- list.dirs(cache_dir, recursive = FALSE, full.names = TRUE)
  keep <- file.exists(file.path(dirs, "reference.sqlite"))
  data.frame(name = basename(dirs[keep]), path = dirs[keep],
             stringsAsFactors = FALSE)
}

#' Install a named reference
#'
#' No reviewed remote artifact exists for this package yet, so this function
#' always errors rather than pretending to download one.
#'
#' @param name reference name.
#' @param version release identifier.
#' @param cache_dir unused while no release exists.
#' @export
install_reference <- function(name, version, cache_dir = NULL) {
  stop("install_reference() has no reviewed release to install.\n",
       "  No TCRprior reference artifact has been published, so there is ",
       "nothing to download and this function will not pretend otherwise.\n",
       "  Use demo_reference() for a synthetic example, or build_reference() ",
       "to index data you already hold locally. For the DeWitt et al. 2018 ",
       "public-TCR reference see data-raw/ingest_dewitt.R, which builds it ",
       "from the CC BY 4.0 Zenodo archive on your own machine.",
       call. = FALSE)
}
