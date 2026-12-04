#' @export
print.tcrprior_result <- function(x, ...) {
  s <- x$summary
  cat(sprintf("<tcrprior_result> %d candidate(s), %d cohort(s)\n",
              nrow(s), nrow(x$cohorts)))
  if (isTRUE(s$is_synthetic[1])) {
    cat("  *** SYNTHETIC reference - results are not biological findings ***\n")
  }
  tab <- table(factor(s$population_status,
                      levels = c("observed", "zero_observed", "not_in_index",
                                 "unsupported_chain", "unsupported_identity",
                                 "no_eligible_donors")))
  tab <- tab[tab > 0]
  for (nm in names(tab)) cat(sprintf("  %-20s %d\n", nm, tab[[nm]]))
  nf <- sum(x$diagnostics$severity == "fatal")
  nw <- sum(x$diagnostics$severity == "warning")
  if (nf || nw) cat(sprintf("  diagnostics: %d fatal, %d warning\n", nf, nw))
  cat("  Research use only. Detection in healthy donors is an observation,",
      "not evidence\n  about antigen specificity, bystander status or safety.\n")
  invisible(x)
}

#' @export
summary.tcrprior_result <- function(object, ...) {
  s <- object$summary
  keep <- c("query_id", "junction_aa", "chain", "population_status",
            "n_detected", "n_eligible", "detection_rate", "ci_low", "ci_high",
            "flags")
  out <- s[, intersect(keep, names(s)), drop = FALSE]
  structure(list(table = out, cohorts = object$cohorts,
                 is_synthetic = isTRUE(s$is_synthetic[1])),
            class = "summary.tcrprior_result")
}

#' @export
print.summary.tcrprior_result <- function(x, ...) {
  if (x$is_synthetic) {
    cat("*** SYNTHETIC reference - not a biological result ***\n")
  }
  print(x$table, row.names = FALSE)
  invisible(x)
}

#' Strata table for one query or all queries
#'
#' @param x a `tcrprior_result`.
#' @param query_id optional query to filter to.
#' @return the stratified rows of the prevalence table.
#' @export
strata_table <- function(x, query_id = NULL) {
  p <- x$prevalence[x$prevalence$stratum_type != "all", , drop = FALSE]
  if (!is.null(query_id)) p <- p[p$query_id %in% query_id, , drop = FALSE]
  rownames(p) <- NULL
  p
}
