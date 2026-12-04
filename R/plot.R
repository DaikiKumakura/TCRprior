#' Plot a result
#'
#' @param x a `tcrprior_result`.
#' @param type `"prevalence"` for detection rates with intervals,
#'   `"coverage"` for how many candidates fall into each status, or
#'   `"strata"` for a stratified comparison.
#' @param cohort restrict to one cohort.
#' @param max_queries truncate to this many candidates, highest detection
#'   first, with a warning naming how many were dropped. Ordering is
#'   deterministic.
#' @param ... ignored.
#' @return a ggplot object.
#' @export
plot.tcrprior_result <- function(x, type = c("prevalence", "coverage",
                                             "strata"),
                                 cohort = NULL, max_queries = 40L, ...) {
  type <- match.arg(type)
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("plotting needs the ggplot2 package; install it or use the tables ",
         "in x$summary and x$prevalence.", call. = FALSE)
  }
  p <- x$prevalence
  if (!is.null(cohort)) {
    if (!cohort %in% p$cohort_id) {
      stop("cohort '", cohort, "' is not in this result.", call. = FALSE)
    }
    p <- p[p$cohort_id == cohort, , drop = FALSE]
  }
  syn <- isTRUE(x$summary$is_synthetic[1])
  subtitle <- if (syn) "SYNTHETIC reference - not a biological result" else NULL

  if (type == "coverage") {
    rows <- p[p$stratum_type == "all", , drop = FALSE]
    tab <- as.data.frame(table(cohort_id = rows$cohort_id,
                               status = rows$status),
                         stringsAsFactors = FALSE)
    tab <- tab[tab$Freq > 0, , drop = FALSE]
    if (!nrow(tab)) return(empty_plot("no candidates to summarise"))
    return(
      ggplot2::ggplot(tab, ggplot2::aes(x = status, y = Freq)) +
        ggplot2::geom_col(fill = "#4C72B0") +
        ggplot2::facet_wrap(~ cohort_id) +
        ggplot2::labs(x = NULL, y = "candidates",
                      title = "Reference answer per candidate",
                      subtitle = subtitle) +
        ggplot2::coord_flip() + tcrprior_theme())
  }

  rows <- if (type == "prevalence") p[p$stratum_type == "all", , drop = FALSE]
          else p[p$stratum_type != "all", , drop = FALSE]
  rows <- rows[rows$status %in% c("observed", "zero_observed"), , drop = FALSE]
  if (!nrow(rows)) {
    return(empty_plot(paste("no candidate has an estimable detection rate;",
                            "see x$prevalence$status")))
  }
  rows <- rows[order(-rows$detection_rate, rows$query_id), , drop = FALSE]
  keep <- unique(rows$query_id)
  if (length(keep) > max_queries) {
    warning(sprintf("showing %d of %d candidates; raise max_queries to see more",
                    max_queries, length(keep)), call. = FALSE)
    keep <- keep[seq_len(max_queries)]
    rows <- rows[rows$query_id %in% keep, , drop = FALSE]
  }
  rows$query_id <- factor(rows$query_id, levels = rev(keep))
  rows$n_label <- sprintf("%d/%d", rows$n_detected, rows$n_eligible)

  g <- ggplot2::ggplot(rows, ggplot2::aes(x = detection_rate,
                                          y = query_id)) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = ci_low, xmax = ci_high),
                           orientation = "y", width = 0.25,
                           colour = "#55668A") +
    ggplot2::geom_point(size = 2, colour = "#4C72B0") +
    ggplot2::geom_text(ggplot2::aes(label = n_label), hjust = -0.25,
                       size = 3, colour = "#333333") +
    ggplot2::scale_x_continuous(labels = function(v) paste0(v * 100, "%"),
                                expand = ggplot2::expansion(mult = c(0.02, 0.18))) +
    ggplot2::labs(x = "donors with the chain detected (exact 95% interval)",
                  y = NULL,
                  title = if (type == "prevalence")
                    "Detection in reference donors" else
                    "Stratified detection in reference donors",
                  subtitle = subtitle) +
    tcrprior_theme()
  if (type == "strata") {
    g <- g + ggplot2::facet_grid(rows = ggplot2::vars(cohort_id),
                                 cols = ggplot2::vars(stratum_value),
                                 scales = "free_y", space = "free_y")
  } else if (length(unique(rows$cohort_id)) > 1L) {
    g <- g + ggplot2::facet_wrap(~ cohort_id)
  }
  g
}

#' @keywords internal
tcrprior_theme <- function() {
  ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      plot.subtitle = ggplot2::element_text(colour = "#B23A48"),
      strip.text = ggplot2::element_text(face = "bold"))
}

#' @keywords internal
empty_plot <- function(msg) {
  ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0, y = 0, label = msg, size = 4) +
    ggplot2::theme_void()
}

# Column names used inside ggplot2::aes() are resolved from the plotted data
# frame, not from the package namespace.
utils::globalVariables(c("status", "Freq", "cohort_id", "detection_rate",
                         "query_id", "ci_low", "ci_high", "n_label",
                         "stratum_value"))
