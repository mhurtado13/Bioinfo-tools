#' PCA analysis and visualization for a samples x features matrix
#'
#' Runs a principal component analysis on any samples x features matrix, optionally colored by
#' a grouping column from \code{coldata}, and saves a PC1 vs. PC2 scatter plot to the
#' "Results/" folder.
#'
#' @param data A samples x features numeric matrix or data frame. Zero-variance and
#'   all-NA columns are dropped automatically.
#' @param coldata Optional data frame of sample-level annotations, with row names matching
#'   the row names of \code{data}. Used to color samples in the PCA plot.
#' @param group_col Optional character. Column name in \code{coldata} used to color/group
#'   samples in the PCA plot. Ignored if \code{coldata} is \code{NULL}. Must be categorical: a numeric column
#'   with more than 10 distinct values (e.g. survival time) gives a warning and is not used to color the plot.
#' @param center Logical. If TRUE (default), center features before PCA (see \code{stats::prcomp}).
#' @param scale Logical. If TRUE (default), scale features to unit variance before PCA.
#' @param file.name Optional character suffix used when saving the PCA plot to \code{Results/}.
#' @param return Logical. If TRUE (default), saves the PCA plot as a PDF in \code{Results/}.
#' @param clinical_vars Optional character vector of columns of \code{coldata}. If given, each of the first
#'   \code{n_pcs} PCs is regressed on each of them (\code{lm(PC ~ variable)}, one variable at a time) and the
#'   R2 (fraction of the variation of the PC explained by the variable) is shown as a heatmap. Numeric columns are
#'   used as they are (linear fit); categorical columns (character, factor, logical) as a factor, so a variable
#'   with several levels gives one R2. P-values are from the F-test of the fit. Samples with a missing value are
#'   left out of that fit.
#' @param n_pcs Integer. Number of PCs in the heatmap (default 10, or fewer if the PCA has fewer).
#'
#' @return A list with:
#' \describe{
#'   \item{pca}{The \code{stats::prcomp} object.}
#'   \item{coords}{A data frame with the PC1/PC2 coordinates, \code{Sample}, and \code{Group} columns.}
#'   \item{var_explained}{Percentage of variance explained by PC1 and PC2.}
#'   \item{plot}{The \code{ggplot2} PCA scatter plot object.}
#'   \item{pc_association}{Only with \code{clinical_vars}: a data frame with one row per PC and clinical variable
#'     (\code{PC}, \code{PC_variance} (\% of the total variance explained by the PC), \code{Variable}, \code{R2},
#'     \code{R2_total} (\code{R2 * PC_variance}: \% of the total variance explained by the variable through that
#'     PC), \code{pvalue}, \code{padj} (Benjamini-Hochberg over all the tests), \code{n} (samples used)).}
#'   \item{heatmap}{Only with \code{clinical_vars}: the \code{ggplot2} heatmap of the R2 (stars:
#'     * padj < 0.05, ** < 0.01, *** < 0.001), saved as \code{Results/PCA_heatmap_<file.name>.pdf} if
#'     \code{return = TRUE}.}
#' }
#' @export
#'
compute.pca.analysis <- function(data, coldata = NULL, group_col = NULL,
                                 center = TRUE, scale = TRUE,
                                 file.name = NULL, return = TRUE,
                                 clinical_vars = NULL, n_pcs = 10) {

  m <- as.matrix(data)
  mode(m) <- "numeric"

  # Drop zero-variance / all-NA features, as needed for PCA to run
  keep <- apply(m, 2, function(x) all(!is.na(x)) && stats::var(x, na.rm = TRUE) != 0)
  m <- m[, keep, drop = FALSE]

  if (nrow(m) < 2 || ncol(m) < 2) {
    stop("Need at least 2 samples and 2 numeric features (with non-zero variance) for PCA.")
  }

  pca <- stats::prcomp(m, center = center, scale. = scale)
  pcs <- as.data.frame(pca$x[, 1:2, drop = FALSE], check.names = FALSE)
  pcs$Sample <- rownames(m)

  if (!is.null(coldata) && !is.null(group_col)) {
    cdf <- as.data.frame(coldata, check.names = FALSE)
    idx <- match(pcs$Sample, rownames(cdf))
    g <- cdf[[group_col]][idx]
    # A continuous variable can't be used as groups: one colour per distinct value
    if (is.numeric(g) && length(unique(g[!is.na(g)])) > 10) {
      warning("`group_col` (", group_col, ") is continuous (more than 10 distinct values): ",
              "it is not used to color the PCA.", call. = FALSE)
      pcs$Group <- "Samples"
      group_col <- NULL
    } else {
      pcs$Group <- as.character(g)
      pcs$Group[is.na(pcs$Group)] <- "Unknown"
    }
  } else {
    pcs$Group <- "Samples"
  }

  var_exp <- summary(pca)$importance[2, 1:2] * 100
  names(var_exp) <- c("PC1", "PC2")

  p <- ggplot2::ggplot(pcs, ggplot2::aes(x = PC1, y = PC2, color = Group)) +
    ggplot2::geom_point(size = 3, alpha = 0.85) +
    ggplot2::geom_text(ggplot2::aes(label = Sample), vjust = -0.7, size = 3, show.legend = FALSE) +
    ggplot2::labs(
      x     = paste0("PC1 (", round(var_exp[["PC1"]], 1), "%)"),
      y     = paste0("PC2 (", round(var_exp[["PC2"]], 1), "%)"),
      color = if (!is.null(group_col)) group_col else "Group"
    ) +
    ggplot2::theme_minimal(base_size = 12)

  if (return) {
    grDevices::pdf(paste0("Results/PCA_plot", if (!is.null(file.name)) paste0("_", file.name), ".pdf"),
        width = 7, height = 6)
    print(p)
    grDevices::dev.off()
  }

  out <- list(pca = pca, coords = pcs, var_explained = var_exp, plot = p)

  # Association of the PCs with clinical variables: R2 of lm(PC ~ variable)
  if (!is.null(clinical_vars)) {
    if (is.null(coldata)) stop("`clinical_vars` needs `coldata`.")
    cdf <- as.data.frame(coldata, check.names = FALSE)
    missing_vars <- setdiff(clinical_vars, colnames(cdf))
    if (length(missing_vars) > 0) stop("Columns not in coldata: ", paste(missing_vars, collapse = ", "))
    idx <- match(rownames(m), rownames(cdf))
    if (all(is.na(idx))) stop("No row names of coldata match the samples of data.")

    # Numeric variables as they are; categorical ones as factors
    vars <- list()
    for (v in clinical_vars) {
      x <- cdf[[v]][idx]
      if (!is.numeric(x)) x <- droplevels(as.factor(x))
      n_values <- length(unique(x[!is.na(x)]))
      if (n_values < 2) {
        warning("`", v, "` has fewer than 2 distinct values in these samples: left out of the heatmap.", call. = FALSE)
        next
      }
      vars[[v]] <- x
    }

    n_pcs <- min(n_pcs, ncol(pca$x))
    pc_names <- colnames(pca$x)[seq_len(n_pcs)]
    var_all <- summary(pca)$importance[2, seq_len(n_pcs)] * 100
    res <- expand.grid(PC = pc_names, Variable = names(vars), stringsAsFactors = FALSE)
    stats_list <- lapply(seq_len(nrow(res)), function(i) {
      x <- vars[[res$Variable[i]]]
      y <- pca$x[, res$PC[i]]
      ok <- !is.na(x)
      x <- x[ok]
      if (is.factor(x)) x <- droplevels(x)
      if (length(unique(x)) < 2 || sum(ok) < 3) return(c(NA_real_, NA_real_, sum(ok)))
      f <- summary(stats::lm(y[ok] ~ x))
      fs <- f$fstatistic
      c(f$r.squared, stats::pf(fs[1], fs[2], fs[3], lower.tail = FALSE), sum(ok))
    })
    stats_mat <- do.call(rbind, stats_list)
    res$PC_variance <- unname(var_all[match(res$PC, pc_names)])
    res$R2 <- stats_mat[, 1]
    res$R2_total <- res$R2 * res$PC_variance
    res$pvalue <- stats_mat[, 2]
    res$n <- stats_mat[, 3]
    res$padj <- stats::p.adjust(res$pvalue, method = "BH")

    pc_labels <- paste0(pc_names, "\n(", round(var_all, 1), "%)")
    res$PC_label <- factor(pc_labels[match(res$PC, pc_names)], levels = pc_labels)
    res$Variable <- factor(res$Variable, levels = rev(names(vars)))
    res$label <- ifelse(is.na(res$R2), "",
                        paste0(sprintf("%.2f", res$R2),
                               ifelse(is.na(res$padj), "",
                                      ifelse(res$padj < 0.001, "***",
                                             ifelse(res$padj < 0.01, "**", ifelse(res$padj < 0.05, "*", ""))))))

    h <- ggplot2::ggplot(res, ggplot2::aes(x = PC_label, y = Variable, fill = R2)) +
      ggplot2::geom_tile(color = "white") +
      ggplot2::geom_text(ggplot2::aes(label = label), size = 3) +
      ggplot2::scale_fill_gradient(low = "white", high = "#B2182B", limits = c(0, 1), na.value = "grey90",
                                   name = "R2") +
      ggplot2::labs(x = NULL, y = NULL) +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(panel.grid = ggplot2::element_blank())

    res$PC_label <- NULL
    res$label <- NULL
    res$Variable <- as.character(res$Variable)
    out$pc_association <- res[, c("PC", "PC_variance", "Variable", "R2", "R2_total", "pvalue", "padj", "n")]
    out$heatmap <- h

    if (return) {
      grDevices::pdf(paste0("Results/PCA_heatmap", if (!is.null(file.name)) paste0("_", file.name), ".pdf"),
                     width = 1.5 + 0.7 * n_pcs, height = 1.5 + 0.35 * length(vars))
      print(h)
      grDevices::dev.off()
    }
  }

  return(out)
}
