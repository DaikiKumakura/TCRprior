#' Build a synthetic demo reference
#'
#' Every sequence, donor and HLA value here is invented. Nothing in it is a
#' biological observation, and every cohort is flagged `is_synthetic` so no
#' output derived from it can be mistaken for a real result. It exists so the
#' package's whole workflow runs offline immediately after installation.
#'
#' The fixture deliberately contains the cases that are easy to get wrong:
#' a complete-observed cohort and a filtered cohort indexed only on chains seen
#' in at least two donors, a TRA-only cohort, a donor with no HLA typing,
#' duplicate sample observations for one donor, and a chain detected in every
#' donor.
#'
#' @param path directory to create.
#' @param overwrite replace an existing directory.
#' @return the path, invisibly.
#' @examples
#' d <- demo_reference()
#' ref <- load_reference(d)
#' print(ref)
#' close_reference(ref)
#' @export
demo_reference <- function(path = tempfile("tcrprior-demo-"),
                           overwrite = FALSE) {
  donor_ids <- sprintf("SYN%02d", 1:10)

  cohorts <- data.frame(
    cohort_id = c("syn_complete", "syn_filtered", "syn_alpha"),
    source_id = "synthetic",
    label = c("Synthetic complete-observed TRB cohort",
              "Synthetic filtered TRB index (>= 2 donors)",
              "Synthetic complete-observed TRA cohort"),
    species = "Homo sapiens",
    tissue = "synthetic_blood",
    assay = "synthetic",
    chain = c("TRB", "TRB", "TRA"),
    identity_level = c("junction", "junction", "junction"),
    coverage_mode = c("complete_observed", "filtered_index",
                      "complete_observed"),
    selection_rule = c("all synthetic observations retained",
                       "retained only chains observed in >= 2 donors",
                       "all synthetic observations retained"),
    version = "synthetic-1",
    stringsAsFactors = FALSE)

  donors <- do.call(rbind, lapply(cohorts$cohort_id, function(ci) {
    data.frame(cohort_id = ci, donor_id = donor_ids,
               eligible = TRUE, stringsAsFactors = FALSE)
  }))

  # TRB observations. SYNSEQ1 is in 3 donors, SYNSEQ2 in 2 (and recorded twice
  # for one donor so that duplicate samples cannot inflate K), SYNSEQ3 in 1
  # donor only, so it is absent from the filtered index while present in the
  # complete one, and SYNSEQ5 is in all 10.
  trb <- rbind(
    data.frame(donor_id = c("SYN01", "SYN02", "SYN03"),
               junction_aa = "CASSYNTHAAAF", v_family = "V07"),
    data.frame(donor_id = c("SYN01", "SYN01", "SYN04"),
               junction_aa = "CASSYNTHCCCF", v_family = "V19"),
    data.frame(donor_id = "SYN05", junction_aa = "CASSYNTHDDDF",
               v_family = "V05"),
    data.frame(donor_id = c("SYN06", "SYN07"), junction_aa = "CASSYNTHEEEF",
               v_family = "V20"),
    data.frame(donor_id = donor_ids, junction_aa = "CASSYNTHWWWF",
               v_family = "V28"),
    stringsAsFactors = FALSE)
  trb$chain <- "TRB"

  counts <- table(trb$junction_aa[!duplicated(trb[, c("donor_id",
                                                      "junction_aa")])])
  public <- names(counts)[counts >= 2]

  observations <- rbind(
    data.frame(cohort_id = "syn_complete", trb, stringsAsFactors = FALSE),
    data.frame(cohort_id = "syn_filtered",
               trb[trb$junction_aa %in% public, , drop = FALSE],
               stringsAsFactors = FALSE),
    data.frame(cohort_id = "syn_alpha", donor_id = c("SYN02", "SYN08"),
               junction_aa = "CAVSYNTHGGGW", v_family = NA_character_,
               chain = "TRA", stringsAsFactors = FALSE))

  # HLA: SYN09 and SYN10 are untyped, so they are unknown for every allele and
  # must never be counted as non-carriers.
  typed <- donor_ids[1:8]
  hla <- do.call(rbind, lapply(cohorts$cohort_id, function(ci) {
    rbind(
      data.frame(cohort_id = ci, donor_id = typed,
                 allele = c("HLA-A*02:01", "HLA-A*02:01", "HLA-A*02:01",
                            "HLA-A*01:01", "HLA-A*01:01", "HLA-A*03:01",
                            "HLA-A*03:01", "HLA-A*01:01"),
                 typing_status = "typed", stringsAsFactors = FALSE),
      # a homozygous donor: the second copy must not double the carrier count
      data.frame(cohort_id = ci, donor_id = "SYN01", allele = "HLA-A*02:01",
                 typing_status = "typed", stringsAsFactors = FALSE))
  }))

  groups <- do.call(rbind, lapply(cohorts$cohort_id, function(ci) {
    data.frame(cohort_id = ci, donor_id = donor_ids, group_name = "SYNGROUP",
               group_value = c(rep("positive", 4), rep("negative", 5),
                               "unknown"),
               stringsAsFactors = FALSE)
  }))

  sources <- data.frame(
    source_id = "synthetic", name = "TCRprior synthetic fixture",
    version = "synthetic-1", license = "CC0 (invented data)",
    commercial_use = "allowed", redistribution = "allowed",
    notes = "All sequences, donors and HLA values are invented.",
    stringsAsFactors = FALSE)

  build_reference(path, cohorts = cohorts, donors = donors,
                  observations = observations, hla_calls = hla,
                  groups = groups, sources = sources,
                  is_synthetic = TRUE, overwrite = overwrite)
  invisible(path)
}

#' Path to the bundled synthetic example candidate CSV
#' @return a file path.
#' @export
demo_candidates_path <- function() {
  system.file("extdata", "synthetic_candidates.csv", package = "TCRprior")
}

#' Build a synthetic curated antigen evidence store
#'
#' Every sequence, epitope and organism here is invented, and the records are
#' flagged synthetic. The fixture carries the cases the real data showed to be
#' easy to get wrong (`docs/feasibility.md` §16.3): a chain whose records name
#' two mutually exclusive organisms, a chain whose only record is V-family
#' discordant, a tumour-antigen record, an oncoviral record that must be
#' classified with the tumour ones, a record with a blank organism, and an
#' alpha-chain record that must not answer a beta query.
#'
#' @param path directory to create.
#' @param overwrite replace an existing directory.
#' @return the path, invisibly.
#' @export
demo_curated <- function(path = tempfile("tcrprior-curated-"),
                         overwrite = FALSE) {
  records <- data.frame(
    receptor_id = sprintf("SYNREC%02d", 1:8),
    chain = c("TRB", "TRB", "TRB", "TRB", "TRB", "TRB", "TRB", "TRA"),
    junction_aa = c("CASSYNTHAAAF", "CASSYNTHCCCF", "CASSYNTHCCCF",
                    "CASSYNTHEEEF", "CASSYNTHWWWF", "CASSYNTHDDDF",
                    "CASSYNTHKKKF", "CAVSYNTHGGGW"),
    v_call = c("TRBV7-9*01", "TRBV19*01", "TRBV28*01", "TRBV20-1*01",
               "TRBV28*01", "TRBV5-1*01", "TRBV19*01", "TRAV12-2*01"),
    epitope = c("SYNEPITOPEA", "SYNEPITOPEB", "SYNEPITOPEC", "SYNEPITOPED",
                "SYNEPITOPEE", "SYNEPITOPEF", "SYNEPITOPEG", "SYNEPITOPEH"),
    source_molecule = c("Synthetic viral protein A",
                        "Synthetic viral protein B",
                        "Synthetic viral protein C",
                        "Synthetic tumour protein D",
                        "Synthetic viral protein E",
                        "Synthetic oncoviral large T antigen",
                        "Synthetic protein G",
                        "Synthetic viral protein H"),
    source_organism = c(
      "Synthetic herpesvirus (invented)",      # non-tumour
      "Synthetic herpesvirus (invented)",      # same chain, organism 1
      "Synthetic coronavirus (invented)",      # same chain, organism 2 -> conflict
      "Homo sapiens (human)",                  # tumour/self
      "Synthetic herpesvirus (invented)",      # V-family discordant below
      "Synthetic papillomavirus (invented)",   # oncovirus -> tumour class
      "",                                      # unknown class
      "Synthetic herpesvirus (invented)"),     # alpha chain
    mhc = c("HLA-A*02:01", "HLA-A*02:01", "HLA-A*01:01", "HLA-A*02:01",
            "HLA-A*03:01", "HLA-A*02:01", "HLA-A*02:01", "HLA-A*02:01"),
    stringsAsFactors = FALSE)
  # SYNREC05 carries V28 while the demo candidate CASSYNTHWWWF is queried with
  # TRBV28*01, so make it discordant on purpose by using a different family.
  records$v_call[5] <- "TRBV13*01"

  sources <- data.frame(
    source_id = "synthetic", name = "TCRprior synthetic curated fixture",
    version = "synthetic-1",
    license = "CC0 (invented data)", commercial_use = "allowed",
    redistribution = "allowed",
    notes = "All sequences, epitopes and organisms are invented.",
    stringsAsFactors = FALSE)
  records$source_id <- "synthetic"

  build_curated(path, records = records, sources = sources,
                is_synthetic = TRUE, overwrite = overwrite)
  invisible(path)
}
