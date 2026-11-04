#' Kaplan-Meier survival analysis on clinical groups
#'
#' Performs Kaplan-Meier survival analysis and log-rank testing, either on a predefined
#' grouping variable (e.g. a clinical risk group or a supervised cell group split), or
#' automatically for each column of a feature matrix. In the latter case, samples
#' are split into "High"/"Low" groups per feature using a quantile cutoff, and only
#' features with a significant log-rank test are returned.
#'
#' @param survival.data A data frame (or tibble) of clinical/survival metadata, with samples as rows.
#' @param PFS Character. Column name in \code{survival.data} with the survival/follow-up time.
#' @param PFS_event Character. Column name in \code{survival.data} with the event indicator
#'   (1 = event occurred, 0 = censored).
#' @param file_name Optional character. Suffix used when saving Kaplan-Meier plots to \code{Results/}.
#' @param features Optional. A samples x features numeric matrix or data frame. If provided (and \code{group_column} is
#'   \code{NULL}), each feature is tested individually. Rows must be the same samples, in the same order, as the rows of
#'   \code{survival.data} (checked by name). Mutually exclusive with \code{group_column}.
#' @param p.value Numeric. Log-rank test threshold used to keep a feature as significant when \code{features} is used:
#'   (adjusted) p-value \code{<= p.value}. Default is 0.05.
#' @param thres Numeric between 0 and 1. Quantile cutoff used to split each feature into
#'   High/Low groups when \code{features} is used (High = at or above the cutoff). Default is 0.5 (median split).
#' @param group_column Optional character. Column name in \code{survival.data} defining a
#'   predefined categorical grouping (e.g. cell group membership, cluster, or trait class). Samples without a value
#'   are left out (with a message). Mutually exclusive with \code{features}.
#' @param p_adjust Character. Method to correct the log-rank p-values for multiple testing across the features (see
#'   \code{stats::p.adjust()}, e.g. \code{"BH"}), when \code{features} is used. Default \code{"none"}.
#'
#' @return
#' If \code{group_column} is provided, a list with:
#' \describe{
#'   \item{km_plot}{The \code{survminer::ggsurvplot} object.}
#'   \item{median_PFS}{Median survival time per group (\code{survminer::surv_median()}).}
#'   \item{p_value}{Log-rank test p-value across groups.}
#'   \item{median_follow_up}{Median follow-up time (reverse Kaplan-Meier).}
#' }
#' If \code{features} is provided, a named list with one \code{Surv() ~ feature} formula per significant feature,
#' and a last element \code{Statistics}: a data frame with the test of every feature (\code{feature}, \code{cutoff},
#' \code{n_high}, \code{n_low}, \code{p_value}, \code{p_adjusted}, \code{significant}). When no feature is significant,
#' the list only contains \code{Statistics} (with a message).
#'
#' A Kaplan-Meier plot (with risk table) is saved as an SVG file to
#' \code{Results/SurvPlot_<group-or-feature>_<file_name>.svg} (\code{Results/SurvPlot_<group-or-feature>.svg} without
#' \code{file_name}; characters not allowed in file names, e.g. "/", replaced by "_"): always for
#' \code{group_column}, and one per significant feature for \code{features}.
#'
#' @details
#' Requires the \code{survival}, \code{survminer}, and \code{gridExtra} packages to be installed.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # Predefined clinical/cell groups
#' compute.survival.analysis(
#'   survival.data = traitdata,
#'   PFS           = "PFS",
#'   PFS_event     = "PFS_event",
#'   group_column  = "Best.Confirmed.Overall.Response",
#'   file_name     = "Tutorial"
#' )
#'
#' # Automatic screening of a feature matrix (e.g. pathway activity scores)
#' compute.survival.analysis(
#'   survival.data = traitdata,
#'   PFS           = "PFS",
#'   PFS_event     = "PFS_event",
#'   features      = pathway_scores,
#'   p.value       = 0.05,
#'   thres         = 0.5,
#'   file_name     = "Tutorial"
#' )
#' }
compute.survival.analysis = function(survival.data, PFS, PFS_event, file_name = NULL,
                                     features = NULL, p.value = 0.05, thres = 0.5, group_column = NULL,
                                     p_adjust = "none") {

  if (!requireNamespace("survival", quietly = TRUE) ||
      !requireNamespace("survminer", quietly = TRUE) ||
      !requireNamespace("gridExtra", quietly = TRUE)) {
    stop("Packages 'survival', 'survminer', and 'gridExtra' are required for compute.survival.analysis().")
  }

  survival.data <- as.data.frame(survival.data) # Tibbles are accepted
  if (!all(c(PFS, PFS_event) %in% colnames(survival.data))) {
    stop("survival.data must have the columns '", PFS, "' and '", PFS_event, "'")
  }
  file_suffix <- if (!is.null(file_name)) paste0("_", file_name) else ""

  ###### CASE 1: Use predefined groups (like patient clusters or risk groups)
  if (!is.null(group_column)) {

    if (!group_column %in% colnames(survival.data)) stop("group_column '", group_column, "' is not a column of survival.data")
    groups <- survival.data[[group_column]]
    keep <- !is.na(groups) # Samples without a group are left out (not a group of their own)
    if (any(!keep)) message(sum(!keep), " samples without a value for '", group_column, "' are left out")

    data_for_model <- data.frame("time" = survival.data[[PFS]],
                                 "status" = survival.data[[PFS_event]],
                                 "coxHL" = paste0("Group_", groups))[keep, , drop = FALSE]

    # Fit Kaplan-Meier survival curves across groups
    km_fit <- survival::survfit(survival::Surv(time, status) ~ coxHL, data = data_for_model)

    # Median PFS per group
    medians <- survminer::surv_median(km_fit)

    # Median follow-up (reverse KM)
    rev_km <- survival::survfit(survival::Surv(time, 1 - status) ~ 1, data = data_for_model)
    median_follow_up <- summary(rev_km)$table["median"]

    # Log-rank test for survival difference among groups
    pval <- survminer::surv_pvalue(km_fit, data = data_for_model)$pval

    # Legend labels from strata names
    strata_names <- gsub("coxHL=", "", names(km_fit$strata))

    p <- survminer::ggsurvplot(km_fit,
                               data = data_for_model,
                               size = 1,
                               conf.int.style = "step",
                               pval = TRUE,
                               risk.table = TRUE,
                               risk.table.col = "strata",
                               legend.labs = strata_names,
                               risk.table.height = 0.3,
                               ggtheme = ggplot2::theme_grey(),
                               title = paste0("Kaplan-Meier: Surv(time, status) ~ ", group_column),
                               xlab = "Time to death/recurrence/progression")

    p$table <- p$table + ggplot2::theme(legend.position = "none")

    combined <- gridExtra::arrangeGrob(p$plot, p$table, ncol = 1, heights = c(2/3, 1/3))
    ggplot2::ggsave(
      filename = paste0("Results/SurvPlot_", gsub("[^A-Za-z0-9._ -]", "_", group_column), file_suffix, ".svg"), # e.g. "/" replaced by "_"
      plot = combined,
      width = 10,
      height = 5,
      units = "in",
      device = "svg"
    )

    return(list(
      km_plot = p,
      median_PFS = medians,
      p_value = pval,
      median_follow_up = median_follow_up
    ))

  ###### CASE 2: Use features to define high/low groups automatically
  } else if (!is.null(features)) {
    if(!identical(make.names(rownames(features)), make.names(rownames(survival.data)))){
      stop("Samples must be the same and in the same order in features and survival.data rows")
    }
    features <- as.data.frame(features, check.names = FALSE)

    # Log-rank test of each feature split into High/Low at its quantile
    tests <- lapply(colnames(features), function(feature) {
      values <- features[[feature]]
      cutoff <- stats::quantile(values, thres, na.rm = TRUE)
      data_for_model <- data.frame("time" = survival.data[[PFS]],
                                   "status" = survival.data[[PFS_event]],
                                   "coxHL" = factor(ifelse(values >= cutoff, paste0("High_", feature), paste0("Low_", feature))))
      km_fit <- tryCatch(survival::survfit(survival::Surv(time, status) ~ coxHL, data = data_for_model), error = function(e) NULL)
      pval <- if (is.null(km_fit) || length(km_fit$strata) < 2) NA_real_ else survminer::surv_pvalue(km_fit, data = data_for_model)$pval
      list(data = data_for_model, fit = km_fit, cutoff = unname(cutoff), pval = pval,
           n_high = sum(values >= cutoff, na.rm = TRUE), n_low = sum(values < cutoff, na.rm = TRUE))
    })
    p_values <- vapply(tests, function(x) x$pval, numeric(1))
    p_adjusted <- stats::p.adjust(p_values, method = p_adjust)
    sig <- which(!is.na(p_adjusted) & p_adjusted <= p.value)

    statistics <- data.frame(feature = colnames(features), cutoff = vapply(tests, function(x) x$cutoff, numeric(1)),
                             n_high = vapply(tests, function(x) x$n_high, numeric(1)), n_low = vapply(tests, function(x) x$n_low, numeric(1)),
                             p_value = p_values, p_adjusted = p_adjusted, significant = seq_along(p_values) %in% sig,
                             stringsAsFactors = FALSE)

    significant_combinations <- list()
    for (n in sig) {
      feature <- colnames(features)[n]
      km_fit <- tests[[n]]$fit
      data_for_model <- tests[[n]]$data
      significant_combinations[[feature]] <- stats::as.formula(paste0("survival::Surv(time, status) ~ `", feature, "`"))

      strata_names <- gsub("coxHL=", "", names(km_fit$strata))

      p <- survminer::ggsurvplot(km_fit,
                                 data = data_for_model,
                                 size = 1,
                                 palette = c("#E7B800", "#2E9FDF"),
                                 conf.int.style = "step",
                                 pval = TRUE,
                                 risk.table = TRUE,
                                 risk.table.col = "strata",
                                 legend.labs = strata_names,
                                 risk.table.height = 0.3,
                                 ggtheme = ggplot2::theme_grey(),
                                 title = paste0("Kaplan-Meier: Surv(time, status) ~ ", feature),
                                 xlab = "Time to death/recurrence/progression")

      p$table <- p$table + ggplot2::theme(legend.position = "none")
      combined <- gridExtra::arrangeGrob(p$plot, p$table, ncol = 1, heights = c(2/3, 1/3))
      ggplot2::ggsave(
        filename = paste0("Results/SurvPlot_", gsub("[^A-Za-z0-9._ -]", "_", feature), file_suffix, ".svg"), # e.g. "/" replaced by "_"
        plot = combined,
        width = 10,
        height = 5,
        units = "in",
        device = "svg"
      )
    }

    threshold <- paste0(if (p_adjust == "none") "p-value" else paste0("adjusted p-value (", p_adjust, ")"), " <= ", p.value)
    if (length(sig) == 0) {
      message("No feature with a significant log-rank test (", threshold, ")")
    } else {
      message(length(sig), " feature(s) with a significant log-rank test (", threshold, "): ", paste(utils::head(colnames(features)[sig], 10), collapse = ", "))
    }
    significant_combinations[["Statistics"]] <- statistics
    return(significant_combinations)

  } else {
    stop("Please provide either 'group_column' for predefined groups or 'features' for feature-based analysis.")
  }
}
