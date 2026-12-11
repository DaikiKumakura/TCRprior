# Recompute every load-bearing number in README.md and docs/feasibility.md
# from the local artifacts, and check it against what the documents say.
#
# WHY THIS EXISTS
#
# Five numeric slips have occurred in this project, all of them when a figure
# produced during a long session was later transcribed by hand:
#   * the Clopper-Pearson test constant, wrong twice (0.02951204, 0.0295129;
#     correct 0.02951305)
#   * the index size in README (11,053,786 vs 11,053,785)
#   * an ingest probe assertion that compared equality where a range was
#     correct
#   * the secondary coverage measure, which silently repeated the primary
#     because identity = "v_family" was not passed
#   * Fisher p reported as 0.406 in five places; correct value 0.657
# That is a pattern, not luck. The documents are the product's whole value, so
# the numbers in them must be re-derivable on demand.
#
# HOW IT AVOIDS REPEATING THE SAME MISTAKE
#
# A script that holds a hand-copied expected value reproduces exactly the
# transcription risk it is meant to catch. So each check asserts TWO
# independent things:
#   (a) the expected literal really occurs in the named document - if the
#       value below was mistyped, this fails, and
#   (b) the value recomputed from the artifact matches that literal.
# The document is the oracle for (b); the artifact is the oracle for (a).
# A check can only pass if the script, the document and the data all agree.
#
# Numbers that are NOT auditable here are listed at the end rather than
# silently omitted: wall-clock timings and remote file sizes.
#
# Usage: Rscript tools/audit_claims.R [reference_dir] [curated_dir]

args <- commandArgs(trailingOnly = TRUE)
ref_dir <- if (length(args) >= 1L) args[[1]] else "refdata/dewitt_reference"
cur_dir <- if (length(args) >= 2L) args[[2]] else "refdata/iedb_curated"

suppressMessages({
  if (requireNamespace("pkgload", quietly = TRUE) &&
      file.exists("DESCRIPTION")) pkgload::load_all(".", quiet = TRUE) else
        library(TCRprior)
})

DOCS <- list(feas = "docs/feasibility.md", readme = "README.md")
doc_text <- lapply(DOCS, function(p) paste(readLines(p, warn = FALSE),
                                           collapse = "\n"))

results <- list()
check <- function(label, actual, literal, doc = "feas", render = NULL) {
  shown <- if (is.null(render)) format(actual, big.mark = ",",
                                       trim = TRUE, scientific = FALSE)
           else render
  in_doc <- grepl(literal, doc_text[[doc]], fixed = TRUE)
  agrees <- identical(as.character(shown), as.character(literal))
  verdict <- if (!in_doc) "LITERAL NOT IN DOC" else
             if (!agrees) "MISMATCH" else "ok"
  results[[length(results) + 1L]] <<- data.frame(
    label = label, documented = literal, recomputed = as.character(shown),
    doc = DOCS[[doc]], verdict = verdict, stringsAsFactors = FALSE)
  invisible(NULL)
}
pc <- function(x, dp = 2L) sprintf(paste0("%.", dp, "f%%"), 100 * x)

# ----------------------------------------------------------- the reference
ref <- load_reference(ref_dir)
con <- ref$con
q1 <- function(sql) DBI::dbGetQuery(con, sql)[[1]]

n_obs <- q1("SELECT COUNT(*) FROM observations")
check("index: chains", n_obs, "11,053,785")
check("index: chains (README)", n_obs, "11,053,785", doc = "readme")
check("index: donors", q1("SELECT COUNT(*) FROM donors"), "666")
check("index: K min", q1("SELECT MIN(n_detected) FROM observations"), "2")
check("index: K max", q1("SELECT MAX(n_detected) FROM observations"), "640")
k2 <- q1("SELECT COUNT(*) FROM observations WHERE n_detected = 2") / n_obs
check("index: share at K=2", k2, "50.69%", render = pc(k2))

nh <- q1("SELECT COUNT(*) FROM strata WHERE stratum_type = 'hla'")
check("strata: HLA patterns", nh, "173")

# Typing coverage per stratum = carriers + confirmed non-carriers. The untyped
# remainder is n_unknown and is excluded, never counted negative. The range in
# the document spans ALL strata, so the 173 HLA patterns AND the CMV group; HLA
# alone is 472-630 and CMV is 641. Filtering to HLA here would make the
# script disagree with a document that is right.
cov <- DBI::dbGetQuery(con,
  "SELECT n_positive + n_negative AS n FROM strata")$n
check("strata: typing coverage min", min(cov), "472")
check("strata: typing coverage max", max(cov), "641")
check("strata: typing coverage median", stats::median(cov), "630")

# ------------------------------------------------- coverage, both query sets
coverage <- function(junctions, identity, v = NULL) {
  d <- data.frame(junction_aa = junctions, chain = "TRB",
                  stringsAsFactors = FALSE)
  if (!is.null(v)) d$v_gene <- v
  s <- assess_tcr(validate_tcr(d), ref, cohorts = ref$cohorts$cohort_id[[1]],
                  identity = identity)$summary
  c(k = sum(s$population_status == "observed"), n = nrow(s))
}

lab <- read.delim("refdata/scheper_labels.tsv", stringsAsFactors = FALSE)
lab$junction_aa <- toupper(trimws(lab$junction_aa))
check("scheper: rows", nrow(lab), "122")
check("scheper: unique junctions", length(unique(lab$junction_aa)), "119")
tested <- trimws(lab$tested) == "yes"
check("scheper: non-reactive", sum(lab$label == "non_reactive"), "67")
check("scheper: reactive", sum(lab$label == "reactive"), "6")
check("scheper: untested", sum(!tested), "49")

uj <- unique(lab$junction_aa)
vm <- lab[match(uj, lab$junction_aa), ]
c1 <- coverage(uj, "junction")
check("independent coverage: covered", c1[["k"]], "57")
check("independent coverage: rate", c1[["k"]] / c1[["n"]], "47.90%",
      render = pc(c1[["k"]] / c1[["n"]]))
check("independent coverage: rate (README)", c1[["k"]] / c1[["n"]], "47.9%",
      doc = "readme", render = pc(c1[["k"]] / c1[["n"]], 1L))
c2 <- coverage(uj, "v_family", vm$v_gene_raw)
check("independent coverage: +V-family", c2[["k"]] / c2[["n"]], "36.13%",
      render = pc(c2[["k"]] / c2[["n"]]))

# Flag rates on the experimentally labelled subsets (§13). Counted per ROW,
# which is what §13's denominators of 67 and 6 are: two of the 67 non-reactive
# junctions (CAWSVLGDEQFF, CAWETNNSPLHF) appear twice. Deduplicating gives
# 23/65 and moves Fisher p from 0.6571 to 0.6563 and power from 0.108 to
# 0.106, so the choice is immaterial - but it is a choice, so it is stated.
# No junction carries both labels, which would have been a real problem.
flagrate <- function(subset_label, thr) {
  j <- lab$junction_aa[lab$label == subset_label]
  d <- data.frame(junction_aa = j, chain = "TRB", stringsAsFactors = FALSE)
  s <- assess_tcr(validate_tcr(d), ref, cohorts = ref$cohorts$cohort_id[[1]],
                  identity = "junction")$summary
  sum(!is.na(s$n_detected) & s$n_detected >= thr)
}
check("flag: non-reactive at K>=10", flagrate("non_reactive", 10L), "24")
check("flag: non-reactive at K>=50", flagrate("non_reactive", 50L), "12")
check("flag: reactive at K>=10", flagrate("reactive", 10L), "1")
check("flag: reactive at K>=50", flagrate("reactive", 50L), "0")

# 3,311 rows, 3,272 distinct junctions. The documented figure is the distinct
# count, which is the right denominator for a coverage rate.
qs <- read.delim("refdata/query_cancer_trb.tsv", stringsAsFactors = FALSE)
qj <- unique(toupper(trimws(qs$junction_aa)))
c3 <- coverage(qj, "junction")
check("IEDB query set: size", c3[["n"]], "3,272")
check("IEDB query set: coverage", c3[["k"]] / c3[["n"]], "45.14%",
      render = pc(c3[["k"]] / c3[["n"]]))
close_reference(ref)

# ------------------------------------------------------- the curated store
if (dir.exists(cur_dir)) {
  cu <- load_curated(cur_dir)
  cq <- function(sql) DBI::dbGetQuery(cu$con, sql)
  n_rec <- cq("SELECT COUNT(*) n FROM records")$n
  check("curated: records", n_rec, "262,162")
  tb <- cq(paste("SELECT chain, antigen_class, COUNT(*) n FROM records",
                 "GROUP BY chain, antigen_class"))
  g <- function(ch, cl) tb$n[tb$chain == ch & tb$antigen_class == cl]
  for (ch in c("TRB", "TRA")) for (cl in c("non_tumour", "tumour", "unknown")) {
    v <- g(ch, cl)
    check(sprintf("curated: %s %s", ch, cl), v,
          format(v, big.mark = ",", trim = TRUE))
  }
  close_curated(cu)
} else {
  message("curated store absent at ", cur_dir, "; its claims not audited")
}

# -------------------------------------------------------- pure arithmetic
# The documented 0.02951305 is the ONE-SIDED bound for an observed zero, which
# is a different quantity from the two-sided Clopper-Pearson upper limit
# (0.03621669 for 0/100). Auditing it against clopper_pearson() would have
# "found" an error that is not there.
cpv <- zero_upper_one_sided(100L)
check("one-sided zero bound, n=100", cpv, "0.02951305",
      render = sprintf("%.8f", cpv))
cp2 <- clopper_pearson(0L, 100L)[[2]]
cat(sprintf("(for contrast, two-sided CP upper for 0/100 = %.8f)
", cp2))
fp <- fisher.test(matrix(c(24L, 43L, 1L, 5L), 2))$p.value
check("Fisher two-sided", fp, "0.657", render = sprintf("%.3f", fp))
pw <- power.prop.test(n = 6, p1 = 24/67, p2 = 1/6, sig.level = 0.05)$power
check("power of the specificity test", pw, "0.108", render = sprintf("%.3f", pw))
nn <- ceiling(power.prop.test(p1 = 24/67, p2 = 1/6, sig.level = 0.05,
                              power = 0.8)$n)
check("chains per group for 80% power", nn, "82")
zb <- -expm1(log(0.05) / 6)
check("0/6 one-sided 95% upper bound", zb, "39%",
      render = sprintf("%.0f%%", zb * 100))

# §23: the labelled set that could settle specificity. Its counts come from
# tools/fetch_caushi_labels.py, which asserts them against the published table;
# re-derived here so §23's figures cannot drift from the file.
cau_path <- "refdata/caushi/caushi_labels.tsv"
if (file.exists(cau_path)) {
  cau <- read.delim(cau_path, stringsAsFactors = FALSE)
  nr <- sum(cau$label == "reactive")
  nn <- sum(cau$label == "non_reactive")
  check("caushi: reactive rows", nr, "72")
  check("caushi: non-reactive rows", nn, "85")
  check("caushi: unique sequences", length(unique(cau$junction_aa)), "151")
  check("caushi: unique non-reactive",
        length(unique(cau$junction_aa[cau$label == "non_reactive"])), "79")
  check("caushi: patients", length(unique(cau$patient)), "8")
  # Power uses the geometric mean of the group sizes as the equal-n
  # approximation, which is what §23.5 states; p1/p2 are §13's observed rates.
  pwc <- power.prop.test(n = sqrt(nr * nn), p1 = 24/67, p2 = 1/6,
                         sig.level = 0.05)$power
  check("caushi: power, rows", pwc, "0.783", render = sprintf("%.3f", pwc))
  pwu <- power.prop.test(n = sqrt(72 * 79), p1 = 24/67, p2 = 1/6,
                         sig.level = 0.05)$power
  check("caushi: power, unique sequences", pwu, "0.768",
        render = sprintf("%.3f", pwu))

  # §24: the measurement's own figures. Recomputed here INDEPENDENTLY of
  # tools/measure_specificity.R rather than by sourcing it, because an audit
  # that re-runs the script it is auditing only proves the script is
  # deterministic. Two separate derivations must agree with the documents.
  cau$junction_aa <- toupper(trimws(cau$junction_aa))
  u <- cau[order(cau$junction_aa, cau$patient), ]
  u <- u[!duplicated(u$junction_aa), ]
  # The reference was closed above, after the coverage checks; reopen it for
  # this block rather than moving the close, so the earlier checks keep the
  # connection lifetime they were written against.
  ref2 <- load_reference(ref_dir)
  on.exit(close_reference(ref2), add = TRUE)
  sp <- assess_tcr(validate_tcr(data.frame(
    junction_aa = u$junction_aa, chain = "TRB", stringsAsFactors = FALSE)),
    ref2, cohorts = ref2$cohorts$cohort_id[[1]],
    identity = "junction")$summary
  sp <- sp[match(u$junction_aa, sp$junction_aa), ]
  fl <- sp$population_status == "observed" &
    !is.na(sp$n_detected) & sp$n_detected >= 10L
  vi <- u$label == "non_reactive"

  check("caushi: viral flagged", sum(fl & vi), "31")
  check("caushi: neoantigen flagged", sum(fl & !vi), "23")
  civ <- clopper_pearson(sum(fl & vi), sum(vi), conf_level = 0.95)
  cin <- clopper_pearson(sum(fl & !vi), sum(!vi), conf_level = 0.95)
  # Both intervals appear only as ranges, so the range string is the literal.
  # feasibility.md writes them with an en dash and README with a hyphen; each
  # document is checked as it is actually written, because the point of the
  # check is that the published string is right.
  rng <- function(ci, sep) sprintf("%.2f%s%.2f%%", 100 * ci[[1]], sep,
                                   100 * ci[[2]])
  check("caushi: viral interval (feas)", civ, "28.44–50.87%",
        render = rng(civ, "–"))
  check("caushi: viral interval (README)", civ, "28.44-50.87%",
        doc = "readme", render = rng(civ, "-"))
  check("caushi: neoantigen interval (feas)", cin, "21.44–43.99%",
        render = rng(cin, "–"))
  check("caushi: neoantigen interval (README)", cin, "21.44-43.99%",
        doc = "readme", render = rng(cin, "-"))
  check("caushi: coverage on the 151", sum(sp$population_status == "observed"),
        "75")

  # The stratified comparison. Only patients contributing both labels carry
  # conditional information; the exact null distribution is the convolution of
  # the per-stratum hypergeometrics.
  obs <- 0L; expd <- 0; dist <- c(1); off <- 0L
  for (p in sort(unique(u$patient))) {
    k <- u$patient == p
    m <- sum(vi[k]); n2 <- sum(!vi[k]); kk <- sum(fl[k])
    if (m > 0L && n2 > 0L && kk > 0L && kk < sum(k)) {
      obs <- obs + sum(fl[k] & vi[k])
      expd <- expd + kk * m / (m + n2)
      lo <- max(0L, kk - n2); hi <- min(kk, m)
      pr <- stats::dhyper(lo:hi, m, n2, kk)
      nd <- numeric(length(dist) + length(pr) - 1L)
      for (i in seq_along(dist)) {
        ix <- i + seq_along(pr) - 1L
        nd[ix] <- nd[ix] + dist[[i]] * pr
      }
      dist <- nd; off <- off + lo
    }
  }
  dist <- dist / sum(dist)
  vals <- off + seq_along(dist) - 1L
  check("caushi: conditional deficit", expd - obs, "1.9493",
        render = sprintf("%.4f", expd - obs))
  check("caushi: conditional one-sided p", sum(dist[vals >= obs]), "0.8667",
        render = sprintf("%.4f", sum(dist[vals >= obs])))
} else {
  message("Caushi label set absent at ", cau_path,
          "; section 23's counts not audited")
}

# ------------------------------------------------------------------ report
# The audit's own total is a documented number too, and it is the one number
# this script never checked: README said 37 while the audit was at 44. Count
# this check itself, so the figure in the document is the figure a reader gets.
# The literal below is hand-written on purpose. Deriving it from the count
# would make the check vacuous: `agrees` would hold by construction and only
# `in_doc` would remain, which a bare "54" anywhere in README would satisfy.
# Adding or removing a check therefore means editing this literal and README
# together, which is the discipline, not an inconvenience.
{
  n_tot <- length(results) + 1L
  check("audit: total claims (README)", n_tot, "54 claims",
        doc = "readme", render = sprintf("%d claims", n_tot))
}

out <- do.call(rbind, results)
print(out, row.names = FALSE)
bad <- out[out$verdict != "ok", , drop = FALSE]
cat(sprintf("\n%d claim(s) audited, %d disagreement(s).\n", nrow(out), nrow(bad)))
if (nrow(bad)) {
  cat("\nDISAGREEMENTS - the documents must be corrected, or this script is",
      "\nwrong about what they should say. Do not publish either way until",
      "\neach line below is resolved:\n")
  print(bad, row.names = FALSE)
}
cat("\nNOT auditable from local artifacts, and therefore unverified here:\n",
    " - build time 840 s and query time 45 s: wall-clock, machine dependent\n",
    " - archive sizes 348.8 MB and 18.53 GB: remote file metadata\n",
    " - the Scheper reactive-fraction cross-check against the paper's own\n",
    "   reported fractions: needs the publication, not the local tables\n",
    " - every quoted licence or terms-of-use sentence: see sections 17 and 19\n",
    sep = "")
if (nrow(bad)) quit(status = 1L)
