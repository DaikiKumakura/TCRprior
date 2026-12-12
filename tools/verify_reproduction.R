# Verify a reproduction in two ordered steps.
#
#   1. Inputs. Every file recorded in tools/input_hashes.tsv is hashed
#      (SHA-256) and compared with the recorded value.
#   2. Claims. Only if step 1 passes, tools/audit_claims.R is run, and its
#      claims must all agree (0 disagreements).
#
# WHY IN THIS ORDER. A claim that fails to reproduce can mean the data differ
# (another snapshot of an upstream export, a changed supplement) or the code
# differs. Without step 1 those cannot be told apart. With it, a failure at
# step 2 after a clean step 1 is a failure of code or environment, and a
# failure at step 1 says which upstream file moved.
#
# Roles in the table (see its header):
#   source, extracted, derived  must match; a mismatch is an input mismatch.
#   snapshot                    sqlite stores that embed a build timestamp. A
#                               rebuild changes their hash on purpose, so a
#                               difference is reported but does not fail.
# Rows with required = no may be absent; if present they must still match.
#
# Exit status: 0 inputs match and all claims agree; 1 claims disagree;
#              2 inputs do not match (the audit is not run).
#
# Usage (from the package root):
#   Rscript tools/verify_reproduction.R [refdata_dir] [--inputs-only]
#
# --inputs-only stops after step 1. Use it after fetching the sources and
# before rebuilding, to confirm you hold the same bytes before spending the
# build time. It cannot be used to claim a reproduction.

args <- commandArgs(trailingOnly = TRUE)
inputs_only <- "--inputs-only" %in% args
args <- setdiff(args, "--inputs-only")
refdir <- if (length(args) >= 1L) args[[1]] else "refdata"

if (!requireNamespace("digest", quietly = TRUE))
  stop("package 'digest' is required (it is an Imports of TCRprior)")
if (!file.exists("tools/input_hashes.tsv"))
  stop("run from the package root: tools/input_hashes.tsv not found")

tab <- read.delim("tools/input_hashes.tsv", comment.char = "#",
                  stringsAsFactors = FALSE, quote = "")
stopifnot(all(c("path", "role", "required", "sha256", "bytes") %in% names(tab)))

sha256_file <- function(p) digest::digest(p, algo = "sha256", file = TRUE)

tab$status <- vapply(seq_len(nrow(tab)), function(i) {
  p <- file.path(refdir, tab$path[i])
  if (!file.exists(p)) return(if (tab$required[i] == "yes") "MISSING" else "absent (optional)")
  if (file.size(p) != tab$bytes[i]) return("MISMATCH (size)")
  if (sha256_file(p) != tab$sha256[i]) "MISMATCH (sha256)" else "ok"
}, character(1))

cat("Step 1 - inputs against tools/input_hashes.tsv (", refdir, ")\n", sep = "")
cat(sprintf("  %-9s %-3s %-18s %s\n", tab$role, tab$required, tab$status, tab$path), sep = "")

# Internal cross-check: the build manifests record the SHA-256 of their store.
for (m in c("dewitt_reference", "iedb_curated")) {
  mf <- file.path(refdir, m, "manifest.json")
  db <- file.path(refdir, m, if (m == "iedb_curated") "curated.sqlite" else "reference.sqlite")
  if (file.exists(mf) && file.exists(db)) {
    rec <- jsonlite::fromJSON(mf)$sqlite_sha256
    cat(sprintf("manifest %-18s records sha256 of its store: %s\n", m,
                if (identical(rec, sha256_file(db))) "agrees" else "DISAGREES"))
  }
}

hard <- tab$role != "snapshot" & !tab$status %in% c("ok", "absent (optional)")
snap <- tab$role == "snapshot" & grepl("^MISMATCH", tab$status)
if (any(snap))
  cat("\nNOTE: snapshot stores differ from the recorded hash. Expected after a\n",
      "rebuild (they embed the build time); the claims below are the check.\n", sep = "")
if (any(hard)) {
  cat("\nINPUT MISMATCH: ", sum(hard), " file(s) are not the recorded bytes.\n",
      "Any audit disagreement would be unattributable between data version and\n",
      "code, so the audit is NOT run. Re-fetch the named source, or record the\n",
      "new hash with a reason if upstream legitimately changed.\n", sep = "")
  quit(status = 2L)
}
cat("\nInputs match.\n")
if (inputs_only) { cat("--inputs-only: audit not run; this is not a reproduction.\n"); quit(status = 0L) }

cat("\nStep 2 - tools/audit_claims.R\n")
rs <- file.path(R.home("bin"), "Rscript")
out <- suppressWarnings(system2(rs, c("tools/audit_claims.R",
         file.path(refdir, "dewitt_reference"), file.path(refdir, "iedb_curated")),
         stdout = TRUE, stderr = TRUE))
status <- attr(out, "status"); if (is.null(status)) status <- 0L
cat(out, sep = "\n")
sumline <- grep("claim\\(s\\) audited", out, value = TRUE)
ok <- status == 0L && length(sumline) == 1L && grepl(", 0 disagreement\\(s\\)", sumline)
cat(if (ok) "\nREPRODUCED: inputs match and every audited claim agrees.\n"
    else "\nNOT REPRODUCED: inputs match, so look at code or environment.\n")
quit(status = if (ok) 0L else 1L)
