# Measure assess_tcr() against the real DeWitt reference.
#
# This is the question the synthetic fixture cannot answer: is a realistic
# query set answerable on a laptop, and how long does it take? It also
# re-measures the coverage figure in docs/feasibility.md through the package's
# own query path rather than through the standalone Python script, which is an
# independent implementation of the same count.
#
# Usage:
#   Rscript data-raw/benchmark_real.R <reference_dir> [query_tsv]
#
# query_tsv defaults to refdata/query_cancer_trb.tsv, the pre-registered
# cancer-related TRB query set built by tools/build_query_set.py.

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("usage: Rscript data-raw/benchmark_real.R <reference_dir> [query_tsv]",
                        call. = FALSE)
ref_dir <- args[[1]]
query_file <- if (length(args) >= 2L) args[[2]] else
  "refdata/query_cancer_trb.tsv"

suppressMessages({
  if (requireNamespace("pkgload", quietly = TRUE) &&
      file.exists("DESCRIPTION")) pkgload::load_all(".", quiet = TRUE) else
        library(TCRprior)
})

ref <- load_reference(ref_dir)
on.exit(close_reference(ref), add = TRUE)
print(ref)

n_obs <- DBI::dbGetQuery(ref$con, "SELECT COUNT(*) AS n FROM observations")$n
message("reference rows: ", n_obs)

if (!file.exists(query_file)) {
  stop("query file not found: ", query_file,
       "\n  Build it with tools/build_query_set.py, or pass another TSV with ",
       "a junction column.", call. = FALSE)
}
q <- utils::read.delim(query_file, stringsAsFactors = FALSE,
                       check.names = FALSE)
message("query file columns: ", paste(names(q), collapse = ", "))

jcol <- intersect(c("junction_aa", "junction", "cdr3", "cdr3_aa"), names(q))[1]
if (is.na(jcol)) stop("no junction column in ", query_file, call. = FALSE)
# Prefer a real gene name: assess_tcr() derives the family itself, and a
# column that already holds a family ("V06") would not parse as a gene.
vcol <- intersect(c("v_gene", "v_gene_raw", "v_call"), names(q))[1]

cand <- data.frame(junction_aa = q[[jcol]], chain = "TRB",
                   stringsAsFactors = FALSE)
if (!is.na(vcol)) cand$v_gene <- q[[vcol]]
cand <- cand[!is.na(cand$junction_aa) & nzchar(cand$junction_aa), ,
             drop = FALSE]
cand <- cand[!duplicated(cand$junction_aa), , drop = FALSE]
message("distinct query junctions: ", nrow(cand))

# Invalid rows are dropped rather than fatal, so the benchmark reports on the
# whole file instead of refusing it; the count of dropped rows is printed.
t0 <- Sys.time()
res <- assess_tcr(cand, ref, cohorts = ref$cohorts$cohort_id[1],
                  invalid = "drop")
elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

dropped <- sum(res$diagnostics$code == "row_dropped")
message(sprintf("assessed %d of %d rows in %.1f s (%.2f ms per candidate); %d dropped as invalid",
                nrow(res$summary), nrow(cand), elapsed,
                1000 * elapsed / nrow(res$summary), dropped))

tab <- table(res$summary$population_status)
print(tab)
hit <- sum(res$summary$population_status == "observed")
message(sprintf("coverage through the package query path: %d/%d = %.2f%%",
                hit, nrow(res$summary), 100 * hit / nrow(res$summary)))

# Distribution of K among the chains that are in the index. This is the
# quantity a deprioritization threshold is chosen against, so print it rather
# than a single summary number.
obs <- res$prevalence[res$prevalence$stratum_type == "all" &
                        res$prevalence$status == "observed", ]
if (nrow(obs)) {
  print(summary(obs$n_detected))
  for (thr in c(2, 5, 10, 25, 50, 100)) {
    message(sprintf("  K >= %3d: %5d chains (%.2f%% of all queries)", thr,
                    sum(obs$n_detected >= thr),
                    100 * sum(obs$n_detected >= thr) / nrow(res$summary)))
  }
}
