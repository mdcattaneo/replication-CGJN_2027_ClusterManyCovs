################################################################################
# CGJN_2026_ManyCovsCluster--simuls--figures.R
#
# Reads output/simulation_summary.csv and produces standalone PDF figures.
################################################################################

rm(list = ls(all.names = TRUE))

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0 || is.na(x)) y else x

parse_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  out <- list()
  for (arg in args) {
    if (!grepl("^--", arg)) next
    item <- sub("^--", "", arg)
    kv <- strsplit(item, "=", fixed = TRUE)[[1]]
    key <- kv[1]
    value <- if (length(kv) > 1) paste(kv[-1], collapse = "=") else TRUE
    out[[key]] <- value
  }
  out
}

integer_arg <- function(x, default) {
  if (is.null(x) || identical(x, "all")) return(default)
  as.integer(strsplit(as.character(x), ",", fixed = TRUE)[[1]])
}

script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
  getwd()
}

args <- parse_args()
current_model_ids <- seq_len(4L)
repo_dir <- script_dir()
output_dir <- file.path(repo_dir, "output")
figures_dir <- file.path(repo_dir, "figures")
dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)

summary_file <- file.path(output_dir, args$input %||% "simulation_summary.csv")
if (!file.exists(summary_file)) stop("Summary file not found: ", summary_file)

summ <- read.csv(summary_file, stringsAsFactors = FALSE)
required_summary <- c("model_id", "error_dependence", "regressor_configuration", "regression",
                      "family", "method", "K_controls", "coverage", "avg_interval_length")
missing_summary <- setdiff(required_summary, names(summ))
if (length(missing_summary) > 0L) stop("Summary file is missing columns: ", paste(missing_summary, collapse = ", "))
summ <- summ[summ$model_id %in% current_model_ids, , drop = FALSE]
if (nrow(summ) == 0L) stop("Summary file has no current-model rows: ", summary_file)
model_filter <- integer_arg(args$models, sort(unique(summ$model_id)))
model_filter <- intersect(model_filter, current_model_ids)


method_order <- list(
  HC = c("HC0", "HC1", "HC2", "HC3", "HCP", "HCLOP"),
  CR = c("CR0", "CR1", "CR2", "CR3", "CRP", "CRLOP")
)

method_labels <- c(HCP = "HC['+']", HCLOP = "HCLO['+']",
                   CRP = "CR['+']", CRLOP = "CRLO['+']")
label_method <- function(x) {
  labels <- x
  matched <- match(x, names(method_labels))
  labels[!is.na(matched)] <- unname(method_labels[matched[!is.na(matched)]])
  parse(text = labels)
}

method_colors <- c(
  CR0 = "#1b9e77", CR1 = "#66a61e", CR2 = "#7570b3",
  CR3 = "#d95f02", CRP = "#000000", CRLOP = "#a6761d",
  HC0 = "#1b9e77", HC1 = "#66a61e", HC2 = "#7570b3", HC3 = "#d95f02",
  HCP = "#000000", HCLOP = "#a6761d"
)

method_pch <- c(CR0 = 16, CR1 = 17, CR2 = 15, CR3 = 19, CRP = 4, CRLOP = 8,
                HC0 = 16, HC1 = 17, HC2 = 15, HC3 = 19, HCP = 4, HCLOP = 8)

method_lty <- c(CR0 = 1, CR1 = 1, CR2 = 1, CR3 = 1, CRP = 1, CRLOP = 1,
                HC0 = 1, HC1 = 1, HC2 = 1, HC3 = 1, HCP = 1, HCLOP = 1)

stat_specs <- list(
  Coverage = list(column = "coverage", label = "", ylim = c(0.50, 1.00), nominal = TRUE),
  Length = list(column = "avg_interval_length", label = "Average interval length", ylim = NULL, nominal = FALSE)
)

file_stem <- function(model_id, family_name, regression_name, stat_key, prefix = "fig") {
  paste0(prefix, "-DGP", as.integer(model_id), "-", family_name, "-", regression_name, "-", stat_key)
}

panel_data <- function(data, family_name, regression_name) {
  data[data$family == family_name & data$regression == regression_name, ]
}

plot_family_panel <- function(data, family_name, yvar, ylab, add_nominal = FALSE, ylim = NULL,
                              methods = method_order[[family_name]]) {
  data <- data[data$method %in% methods, ]

  if (nrow(data) == 0 || all(!is.finite(data[[yvar]]))) {
    plot.new()
    text(0.5, 0.5, "No data", col = "gray40")
    return(invisible(NULL))
  }

  if (is.null(ylim)) {
    yy <- data[[yvar]]
    yy <- yy[is.finite(yy)]
    pad <- 0.05 * diff(range(yy, na.rm = TRUE))
    if (!is.finite(pad) || pad == 0) pad <- 0.02
    ylim <- range(yy, na.rm = TRUE) + c(-pad, pad)
  }

  x_col <- "K_controls"
  x_right <- max(data[[x_col]], na.rm = TRUE)
  x_pad <- 0.05 * max(1, x_right)
  xlim <- c(-x_pad, x_right + x_pad)
  x_ticks <- sort(unique(c(pretty(c(0, x_right)), x_right)))
  x_ticks <- x_ticks[x_ticks >= 0 & x_ticks <= x_right]

  plot(NA, NA, xlim = xlim, ylim = ylim, axes = FALSE,
       xlab = expression(paste("Number of nuisance controls (", K[n]^z, ")")),
       ylab = "", main = "", xaxs = "i")
  axis(1, at = x_ticks)
  axis(2)
  box()
  if (add_nominal) abline(h = 0.95, lty = 2, col = "gray40")

  focus_method <- if (identical(family_name, "HC")) "HC3" else "CR3"
  draw_methods <- c(setdiff(methods, focus_method), intersect(focus_method, methods))
  used <- character(0)
  used_lwd <- numeric(0)
  used_cex <- numeric(0)
  for (m in draw_methods) {
    dd <- data[data$method == m, ]
    if (nrow(dd) == 0) next
    dd <- dd[order(dd[[x_col]]), ]
    is_focus <- identical(m, focus_method)
    line_width <- if (is_focus) 2.8 else 1.7
    point_cex <- if (is_focus) 1.45 else 1.25
    line_type <- "b"
    line_col <- method_colors[[m]]
    lines(dd[[x_col]], dd[[yvar]], type = "l", lwd = line_width,
          col = line_col, lty = method_lty[[m]])
    points(dd[[x_col]], dd[[yvar]], pch = method_pch[[m]],
           col = line_col, cex = point_cex, lwd = 1.6)
    used <- c(used, m)
    used_lwd <- c(used_lwd, line_width)
    used_cex <- c(used_cex, point_cex)
  }

  if (length(used) > 0) {
    legend_cols <- method_colors[used]
    nonfocus <- used != focus_method
    legend_cols[nonfocus] <- grDevices::adjustcolor(legend_cols[nonfocus], alpha.f = 0.85)
    legend("bottomleft", legend = label_method(used), col = legend_cols, pch = method_pch[used],
           lty = method_lty[used], lwd = used_lwd, pt.cex = used_cex,
           bty = "n", cex = 0.70, ncol = 2)
  }
}

write_figure <- function(data, model_id, family_name, regression_name, stat_key) {
  stat <- stat_specs[[stat_key]]
  stem <- file_stem(model_id, family_name, regression_name, stat_key, "fig")
  pdf_file <- file.path(figures_dir, paste0(stem, ".pdf"))

  pdf(pdf_file, width = 5.2, height = 4.1)
  oldpar <- par(mar = c(4.3, 3.0, 0.4, 0.8))
  tryCatch({
    plot_family_panel(panel_data(data, family_name, regression_name), family_name, stat$column,
                      stat$label, add_nominal = stat$nominal, ylim = stat$ylim)
  }, finally = {
    par(oldpar)
    dev.off()
  })

  message("Wrote figure: ", pdf_file)
  invisible(pdf_file)
}

scenarios <- unique(summ[, c("model_id", "error_dependence", "regressor_configuration")])
scenarios <- scenarios[scenarios$model_id %in% model_filter, ]
scenarios <- scenarios[order(scenarios$model_id), ]

for (i in seq_len(nrow(scenarios))) {
  sc <- scenarios[i, ]
  data_sc <- summ[summ$model_id == sc$model_id, ]
  for (regression_name in c("short", "long")) {
    for (family_name in names(method_order)) {
      for (stat_key in names(stat_specs)) {
        write_figure(data_sc, sc$model_id, family_name, regression_name, stat_key)
      }
    }
  }
}

write_overview_figure <- function(data, methods, stat_key, filename, ylim = NULL) {
  stat <- stat_specs[[stat_key]]
  if (is.null(ylim)) ylim <- stat$ylim
  pdf_file <- file.path(figures_dir, filename)
  pdf(pdf_file, width = 5.2, height = 4.1)
  oldpar <- par(mar = c(4.3, 3.0, 0.4, 0.8))
  tryCatch({
    plot_family_panel(data, "CR", stat$column, stat$label,
                      add_nominal = stat$nominal, ylim = ylim,
                      methods = methods)
  }, finally = {
    par(oldpar)
    dev.off()
  })
  message("Wrote overview figure: ", pdf_file)
  invisible(pdf_file)
}

if (4L %in% model_filter) {
  overview_data <- summ[summ$model_id == 4L & summ$family == "CR" & summ$regression == "long", ]
  if (nrow(overview_data) > 0L) {
    write_overview_figure(overview_data, c("CR0", "CR1", "CR2", "CR3"), "Coverage",
                          "fig-overview-dgp4-cr-long.pdf")
    write_overview_figure(overview_data, c("CRP", "CRLOP"), "Coverage",
                          "fig-overview-dgp4-cr-long-coverage-unbiased.pdf")
    write_overview_figure(overview_data, c("CR0", "CR1", "CR2", "CR3"), "Length",
                          "fig-overview-dgp4-cr-long-length-crk.pdf",
                          ylim = c(0.2, 1.0))
    write_overview_figure(overview_data, c("CRP", "CRLOP"), "Length",
                          "fig-overview-dgp4-cr-long-length-unbiased.pdf",
                          ylim = c(0.2, 1.0))
  }
}
