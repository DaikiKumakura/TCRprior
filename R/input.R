#' Read a candidate table
#'
#' @param path path to a UTF-8 delimited file.
#' @param format `"table"` for a plain CSV/TSV with TCRprior column names, or
#'   `"airr"` for an AIRR rearrangement TSV, which must carry `junction_aa` and
#'   `locus`. `cdr3_aa` is **not** accepted as a substitute for `junction_aa`:
#'   in strict AIRR the former excludes the conserved flanking residues that
#'   the reference index includes, and converting between them requires
#'   coordinates this package does not have.
#' @param ... passed to [utils::read.delim()].
#' @return a plain data.frame; no validation is performed here.
#' @export
read_tcr <- function(path, format = c("table", "airr"), ...) {
  format <- match.arg(format)
  if (!file.exists(path)) stop("file not found: ", path, call. = FALSE)
  sep <- if (grepl("\\.tsv$|\\.tab$|\\.txt$", path, ignore.case = TRUE)) "\t" else ","
  x <- utils::read.delim(path, sep = sep, stringsAsFactors = FALSE,
                         check.names = FALSE, na.strings = c("NA", ""), ...)
  if (format == "airr") {
    if (!"junction_aa" %in% names(x)) {
      if ("cdr3_aa" %in% names(x)) {
        stop("AIRR input has 'cdr3_aa' but not 'junction_aa'. In strict AIRR ",
             "cdr3_aa excludes the two conserved flanking residues that this ",
             "package's reference includes. Supply junction_aa, or add the ",
             "anchors yourself from the source alignment; TCRprior will not ",
             "guess them.", call. = FALSE)
      }
      stop("AIRR input must have a 'junction_aa' column.", call. = FALSE)
    }
    if (!"locus" %in% names(x)) {
      stop("AIRR input must have a 'locus' column.", call. = FALSE)
    }
    names(x)[names(x) == "locus"] <- "chain"
    if ("v_call" %in% names(x)) names(x)[names(x) == "v_call"] <- "v_gene"
    if ("j_call" %in% names(x)) names(x)[names(x) == "j_call"] <- "j_gene"
  }
  x
}

#' Validate and normalise a candidate table
#'
#' @param x a data.frame or something coercible by [as.data.frame()].
#' @return a list of class `tcrprior_input` with `data` (the normalised rows,
#'   input order preserved, raw values retained in `*_raw` columns) and
#'   `problems` (a data.frame with one row per issue: `row`, `query_id`,
#'   `field`, `code`, `severity`, `message`). Nothing is dropped here, so the
#'   caller decides what a fatal problem is.
#' @examples
#' x <- data.frame(junction_aa = c("CASSLGQETQYF", "CASSLGQETQYX"),
#'                 chain = c("TRB", "TRB"))
#' v <- validate_tcr(x)
#' v$problems[, c("row", "code", "severity")]
#' @export
validate_tcr <- function(x) {
  if (!is.data.frame(x)) x <- as.data.frame(x, stringsAsFactors = FALSE)
  prob <- list()
  add <- function(row, field, code, severity, message) {
    prob[[length(prob) + 1L]] <<- data.frame(
      row = row, field = field, code = code, severity = severity,
      message = message, stringsAsFactors = FALSE
    )
  }

  required <- c("junction_aa", "chain")
  missing_cols <- setdiff(required, names(x))
  if (length(missing_cols)) {
    stop("candidate table is missing required column(s): ",
         paste(missing_cols, collapse = ", "),
         ". The minimal input is two columns, junction_aa and chain.",
         call. = FALSE)
  }
  if (nrow(x) == 0L) {
    stop("candidate table has no rows.", call. = FALSE)
  }

  n <- nrow(x)
  optional <- c("query_id", "receptor_id", "v_gene", "j_gene", "hla",
                "target_peptide", "sample_id", "label")
  for (col in optional) if (!col %in% names(x)) x[[col]] <- NA_character_

  out <- data.frame(
    row = seq_len(n),
    query_id = as.character(x$query_id),
    junction_aa_raw = as.character(x$junction_aa),
    chain_raw = as.character(x$chain),
    v_gene_raw = as.character(x$v_gene),
    j_gene_raw = as.character(x$j_gene),
    hla_raw = as.character(x$hla),
    target_peptide = toupper(trimws(as.character(x$target_peptide))),
    receptor_id = as.character(x$receptor_id),
    sample_id = as.character(x$sample_id),
    label = as.character(x$label),
    stringsAsFactors = FALSE
  )

  # query_id: auto-generate stable ids by input order; reject duplicates.
  auto <- sprintf("Q%06d", seq_len(n))
  blank <- is.na(out$query_id) | !nzchar(trimws(out$query_id))
  out$query_id[blank] <- auto[blank]
  out$query_id <- trimws(out$query_id)
  dup <- duplicated(out$query_id) | duplicated(out$query_id, fromLast = TRUE)
  for (i in which(dup)) {
    add(i, "query_id", "duplicate_query_id", "fatal",
        sprintf("query_id '%s' appears more than once; ids must be unique.",
                out$query_id[i]))
  }

  out$junction_aa <- normalise_junction(out$junction_aa_raw)
  jclass <- classify_junction(out$junction_aa)
  msgs <- c(
    empty = "junction_aa is empty or NA; it is required.",
    internal_whitespace = "junction_aa contains internal whitespace.",
    nucleotide_like = paste("junction_aa looks like a nucleotide sequence",
                            "(only A/C/G/T). TCRprior does not translate;",
                            "supply amino acids."),
    bad_alphabet = paste("junction_aa contains characters outside",
                         "ACDEFGHIKLMNPQRSTVWY (stop codons and ambiguity",
                         "characters are not accepted).")
  )
  for (i in which(jclass != "ok")) {
    add(i, "junction_aa", jclass[i], "fatal", msgs[[jclass[i]]])
  }

  out$chain <- normalise_chain(out$chain_raw)
  for (i in which(is.na(out$chain))) {
    add(i, "chain", "invalid_chain", "fatal",
        sprintf(paste("chain '%s' is not recognised. Supported: TRA, TRB and",
                      "the aliases alpha/beta, TCRA/TCRB. TRG, TRD and B-cell",
                      "receptors are out of scope in 0.1."),
                out$chain_raw[i]))
  }

  vf <- v_family_of(out$v_gene_raw)
  out$v_family <- vf$v_family
  out$v_family_status <- vf$status
  for (i in which(vf$status == "ambiguous")) {
    add(i, "v_gene", "ambiguous_v_call", "warning",
        sprintf(paste("v_gene '%s' names genes from more than one V family;",
                      "treated as unknown rather than resolved to the first."),
                out$v_gene_raw[i]))
  }
  for (i in which(vf$status == "unparsed")) {
    add(i, "v_gene", "unparsed_v_call", "warning",
        sprintf("v_gene '%s' is not a recognised TRBV call; treated as unknown.",
                out$v_gene_raw[i]))
  }

  hl <- normalise_hla(out$hla_raw)
  out$hla <- hl$allele
  out$hla_locus <- hl$locus
  out$hla_status <- hl$status
  for (i in which(hl$status == "low_resolution")) {
    add(i, "hla", "low_resolution_hla", "warning",
        sprintf(paste("hla '%s' is below two-field resolution; it will not be",
                      "promoted to a specific allele and no HLA-stratified",
                      "rate will be computed for it."), out$hla_raw[i]))
  }
  for (i in which(hl$status == "unparsed")) {
    add(i, "hla", "unparsed_hla", "warning",
        sprintf("hla '%s' is not a recognised class I/II allele name.",
                out$hla_raw[i]))
  }

  # Unusual junction length is a QC warning, never a rejection: it is not
  # biological proof that the sequence is wrong.
  len <- nchar(out$junction_aa)
  for (i in which(jclass == "ok" & (len < 8 | len > 30))) {
    add(i, "junction_aa", "unusual_length", "warning",
        sprintf("junction_aa length %d is outside the usual 8-30 range.", len[i]))
  }
  for (i in which(jclass == "ok" & !grepl("^C", out$junction_aa))) {
    add(i, "junction_aa", "unusual_anchor", "warning",
        "junction_aa does not start with C; AIRR junctions normally do.")
  }

  # Paired receptors: one TRA and one TRB per receptor_id, or flag it.
  rid <- out$receptor_id
  has_rid <- !is.na(rid) & nzchar(trimws(rid))
  out$pairing <- ifelse(has_rid, "unresolved", "no_receptor_id")
  if (any(has_rid)) {
    for (g in unique(rid[has_rid])) {
      idx <- which(has_rid & rid == g)
      ch <- out$chain[idx]
      if (length(idx) == 1L) {
        out$pairing[idx] <- "singleton"
      } else if (length(idx) == 2L && setequal(ch, c("TRA", "TRB"))) {
        out$pairing[idx] <- "paired"
      } else {
        out$pairing[idx] <- "ambiguous"
        for (i in idx) {
          add(i, "receptor_id", "ambiguous_receptor", "fatal",
              sprintf(paste("receptor_id '%s' has %d rows with chains {%s}.",
                            "A known pair is exactly one TRA and one TRB.",
                            "Split the pairs or drop receptor_id; TCRprior",
                            "will not guess the pairing."),
                      g, length(idx), paste(sort(ch), collapse = ", ")))
        }
      }
    }
  }

  problems <- if (length(prob)) do.call(rbind, prob) else
    data.frame(row = integer(0), field = character(0), code = character(0),
               severity = character(0), message = character(0),
               stringsAsFactors = FALSE)
  if (nrow(problems)) {
    problems$query_id <- out$query_id[problems$row]
    problems <- problems[order(problems$row), c("row", "query_id", "field",
                                                "code", "severity", "message")]
    rownames(problems) <- NULL
  } else {
    problems$query_id <- character(0)
    problems <- problems[, c("row", "query_id", "field", "code", "severity",
                             "message")]
  }

  structure(list(data = out, problems = problems), class = "tcrprior_input")
}

#' @export
print.tcrprior_input <- function(x, ...) {
  nf <- sum(x$problems$severity == "fatal")
  nw <- sum(x$problems$severity == "warning")
  cat(sprintf("<tcrprior_input> %d row(s), %d fatal problem(s), %d warning(s)\n",
              nrow(x$data), nf, nw))
  if (nrow(x$problems)) print(utils::head(x$problems, 10))
  invisible(x)
}
