# Build a TCRprior curated antigen evidence store from a local IEDB export.
#
#   Vita R et al. The Immune Epitope Database (IEDB): 2018 update.
#   Nucleic Acids Res. 2019;47(D1):D339-D343.
#   Export: "TCR" full export (receptor_full_v3 / tcr_full_v3.csv) from
#   https://www.iedb.org/ . CEDAR (https://cedar.iedb.org/) ships the same
#   format and the same terms.
#
# RIGHTS - READ BEFORE CHANGING ANYTHING HERE
#
# IEDB names no licence. NIAID "places no restrictions on the use or
# distribution of the data contained within the IEDB", but also states it
# "cannot provide comment or unrestricted permission concerning the use,
# copying, or distribution" because submitters "may claim patent, copyright,
# or other intellectual property rights" in their contributions, and that
# redistributors "are expected to adhere to the terms and conditions asserted
# by the copyright holder" (docs/feasibility.md §17, accessed 2026-12-04).
#
# Consequences, binding (MEMO revision 0.4 item 8):
#   * This script downloads nothing. You obtain the export yourself.
#   * The built store stays on your machine. Do not bundle it in a package,
#     commit it, or publish it. refdata/ is gitignored for this reason.
#   * The source record carries redistribution = "not cleared" and
#     commercial_use = "not cleared" so the limit reaches every
#     provenance.json written from a result.
#   * IEDB is acknowledged, as the terms request.
# This is stricter than the population reference (Zenodo 1248193, CC BY 4.0).
# Do not copy the population reference's rights fields over to this one.
#
# WHAT A HIT MEANS, AND WHAT IT DOES NOT
#
# A record says that a chain with this exact junction was reported with this
# antigen. It does not say the candidate recognises it. The measurement in
# docs/feasibility.md §16.3 settles this: three of eight hits on an
# independent 2019 cohort had SARS-CoV-2 as their only non-tumour evidence,
# which postdates the samples, and one chain matched five mutually exclusive
# epitopes. Nothing downstream may turn a record into a specificity.
#
# Usage:
#   Rscript data-raw/ingest_iedb.R <tcr_full_v3.csv> <output_dir>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop("usage: Rscript data-raw/ingest_iedb.R <tcr_full_v3.csv> <output_dir>",
       call. = FALSE)
}
csv_path <- normalizePath(args[[1]], mustWork = TRUE)
out <- args[[2]]

suppressMessages({
  if (requireNamespace("pkgload", quietly = TRUE) &&
      file.exists("DESCRIPTION")) pkgload::load_all(".", quiet = TRUE) else
        library(TCRprior)
})

# The export has a TWO-ROW header: a group row ("Chain 1", "Epitope", ...)
# then a field row ("Junction Calculated", "Source Organism", ...). Column
# positions are resolved from those names rather than hard-coded, because a
# silently wrong column yields zero hits, which would look like a real result.
hdr <- utils::read.csv(csv_path, nrows = 2L, header = FALSE,
                       colClasses = "character", check.names = FALSE)
grp <- trimws(as.character(unlist(hdr[1, ])))
fld <- trimws(as.character(unlist(hdr[2, ])))

col_of <- function(group, field) {
  i <- which(grp == group & fld == field)
  if (length(i) != 1L) {
    stop("expected exactly one '", group, " / ", field, "' column, found ",
         length(i), ". The export layout has changed; fix this script rather ",
         "than guessing a position.", call. = FALSE)
  }
  i
}

C_RECEPTOR <- col_of("Receptor", "IEDB Receptor ID")
C_EPITOPE <- col_of("Epitope", "Name")
C_MOLECULE <- col_of("Epitope", "Source Molecule")
C_ORGANISM <- col_of("Epitope", "Source Organism")
C_MHC <- col_of("Assay", "MHC Allele Names")
CHAINS <- list(
  list(type = col_of("Chain 1", "Type"),
       junc = col_of("Chain 1", "Junction Calculated"),
       vcur = col_of("Chain 1", "Curated V Gene"),
       vcal = col_of("Chain 1", "Calculated V Gene")),
  list(type = col_of("Chain 2", "Type"),
       junc = col_of("Chain 2", "Junction Calculated"),
       vcur = col_of("Chain 2", "Curated V Gene"),
       vcal = col_of("Chain 2", "Calculated V Gene")))
message("resolved columns: receptor=", C_RECEPTOR, " organism=", C_ORGANISM,
        " chain1 junction=", CHAINS[[1]]$junc,
        " chain2 junction=", CHAINS[[2]]$junc)

raw <- utils::read.csv(csv_path, skip = 2L, header = FALSE,
                       colClasses = "character", check.names = FALSE,
                       quote = "\"", na.strings = character(0))
message("records read: ", nrow(raw))

pick <- function(a, b) ifelse(nzchar(trimws(a)), trimws(a), trimws(b))

parts <- list()
for (ch in CHAINS) {
  ctype <- tolower(trimws(raw[[ch$type]]))
  keep <- grepl("alpha|beta", ctype, fixed = FALSE)
  if (!any(keep)) next
  junc <- toupper(trimws(raw[[ch$junc]][keep]))
  ok <- nzchar(junc)
  if (!any(ok)) next
  idx <- which(keep)[ok]
  parts[[length(parts) + 1L]] <- data.frame(
    receptor_id = trimws(raw[[C_RECEPTOR]][idx]),
    chain = ifelse(grepl("beta", ctype[keep][ok]), "TRB", "TRA"),
    junction_aa = junc[ok],
    v_call = pick(raw[[ch$vcur]][idx], raw[[ch$vcal]][idx]),
    epitope = trimws(raw[[C_EPITOPE]][idx]),
    source_molecule = trimws(raw[[C_MOLECULE]][idx]),
    source_organism = trimws(raw[[C_ORGANISM]][idx]),
    mhc = trimws(raw[[C_MHC]][idx]),
    stringsAsFactors = FALSE)
}
records <- do.call(rbind, parts)
message("chain records extracted: ", nrow(records))

# Drop junctions that are not usable amino-acid keys. Report how many, because
# a silent drop would quietly shrink the reference.
cls <- classify_junction(records$junction_aa)
if (any(cls != "ok")) {
  message("dropping ", sum(cls != "ok"), " record(s) with an unusable ",
          "junction (", paste(names(sort(table(cls[cls != "ok"]),
                                         decreasing = TRUE)),
                              collapse = ", "), ")")
  records <- records[cls == "ok", , drop = FALSE]
}

# Collapse exact duplicates: the export repeats a receptor once per assay, and
# the store holds records, not assay rows.
key <- do.call(paste, c(records[, c("chain", "junction_aa", "v_call",
                                    "epitope", "source_molecule",
                                    "source_organism", "mhc")], sep = "\r"))
records <- records[!duplicated(key), , drop = FALSE]
message("after collapsing duplicate assay rows: ", nrow(records))

records$antigen_class <- classify_antigen_source(records$source_organism)
print(table(records$chain, records$antigen_class))

sources <- data.frame(
  source_id = "iedb",
  name = paste("IEDB curated T-cell receptor records",
               "(Vita et al. 2019, Nucleic Acids Res 47:D339)"),
  version = paste0("tcr_full_v3 export, local file ", basename(csv_path)),
  license = "no named licence; see IEDB terms of use",
  commercial_use = "not cleared",
  redistribution = "not cleared",
  notes = paste("NIAID places no restrictions of its own but cannot grant",
                "unrestricted permission, because submitters may hold",
                "copyright in contributed data; redistributors must follow",
                "the copyright holder's terms (accessed 2026-12-04).",
                "Built locally; nothing is redistributed by TCRprior.",
                "IEDB acknowledged as the terms request."),
  stringsAsFactors = FALSE)
records$source_id <- "iedb"

message("building curated store in ", out, " ...")
build_curated(out, records = records, sources = sources,
              is_synthetic = FALSE, overwrite = TRUE)

cu <- load_curated(out)
print(cu)

# ---------------------------------------------------- positive control first
# A zero would be indistinguishable from a broken lookup, so check a chain
# known to be present before trusting any absence.
ctl <- "CASSYLGNTGELFF"
probe <- curated_evidence(
  data.frame(junction_aa = c(ctl, "CASSWWWWWWWWWWWWWWWF"), chain = "TRB",
             v_gene = c("TRBV6-5*01", "TRBV19*01"), stringsAsFactors = FALSE),
  cu)
print(probe$summary[, c("junction_aa", "curated_status", "n_records",
                        "n_non_tumour", "n_tumour",
                        "n_distinct_source_organisms",
                        "any_v_family_concordant", "flags")])
hit <- probe$summary[probe$summary$junction_aa == ctl, ]
if (hit$curated_status != "curated_record_found") {
  stop("positive control '", ctl, "' was not found. The lookup is broken; do ",
       "not trust any absence reported by this store.", call. = FALSE)
}
message("positive control found with ", hit$n_records, " record(s).")

absent <- probe$summary[probe$summary$junction_aa != ctl, ]
stopifnot(absent$curated_status == "no_curated_record",
          absent$n_records == 0L,
          is.na(absent$any_v_family_concordant))
message("absence is reported as no_curated_record and asserts nothing.")

close_curated(cu)
message("done: ", normalizePath(out))
