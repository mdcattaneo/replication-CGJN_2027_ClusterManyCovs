################################################################################
# CGJN_2026_ManyCovsCluster--simuls--tables.R
#
# Reads output/raw_manifest.csv and output/raw/*.csv.gz, writes summary CSV files to output/,
# and writes final LaTeX panel tables to tables/.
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

script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
  getwd()
}

integer_arg <- function(x, default) {
  if (is.null(x) || identical(x, "all")) return(default)
  as.integer(strsplit(as.character(x), ",", fixed = TRUE)[[1]])
}

args <- parse_args()
current_model_ids <- seq_len(4L)
repo_dir <- script_dir()
output_dir <- file.path(repo_dir, "output")
tables_dir <- file.path(repo_dir, "tables")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(tables_dir, showWarnings = FALSE, recursive = TRUE)

raw_manifest_file <- file.path(output_dir, args$manifest %||% "raw_manifest.csv")
summary_file <- file.path(output_dir, args$output %||% "simulation_summary.csv")

required_raw <- c("model_id", "error_dependence", "regressor_configuration", "covariate_type",
                  "leverage_design", "regression", "family", "method", "K_controls",
                  "K_total", "n", "G", "T_max", "cover", "t_stat", "interval_length")
summary_vars <- c("model_id", "error_dependence", "regressor_configuration", "covariate_type",
                  "leverage_design", "regression", "family", "method", "K_controls", "K_total",
                  "n", "G", "T_max")

mean_na <- function(x) mean(x, na.rm = TRUE)

prepare_raw <- function(raw, source = "raw chunk") {
  missing_raw <- setdiff(required_raw, names(raw))
  if (length(missing_raw) > 0L) {
    stop(source, " is missing columns: ", paste(missing_raw, collapse = ", "))
  }
  if (!"hadamard_fail" %in% names(raw)) raw$hadamard_fail <- NA_integer_
  if (!"not_psd_raw" %in% names(raw)) raw$not_psd_raw <- NA_integer_
  raw$reject <- ifelse(!is.na(raw$t_stat), as.integer(abs(raw$t_stat) > qnorm(0.975)), NA_integer_)
  raw
}

summarize_raw <- function(raw) {
  value_vars <- intersect(c("cover", "reject", "interval_length", "se", "variance", "negative_raw",
                            "hadamard_fail", "not_psd_raw", "leverage_short", "leverage_long",
                            "varkappa_x", "varkappa_u"), names(raw))
  agg <- aggregate(raw[, value_vars], by = raw[summary_vars], FUN = mean_na)
  rename <- c(cover = "coverage", reject = "rejection", interval_length = "avg_interval_length",
              se = "avg_se", variance = "avg_variance", negative_raw = "negative_rate",
              hadamard_fail = "hadamard_fail_rate", not_psd_raw = "not_psd_rate",
              leverage_short = "avg_leverage_short", leverage_long = "avg_leverage_long")
  for (nm in names(rename)) names(agg)[names(agg) == nm] <- rename[[nm]]
  counts <- aggregate(raw$cover, by = raw[summary_vars], FUN = length)
  names(counts)[ncol(counts)] <- "replication_method_rows"
  merge(agg, counts, by = summary_vars, all.x = TRUE, sort = FALSE)
}

read_raw_chunk <- function(file) {
  read.csv(file, stringsAsFactors = FALSE)
}

if (file.exists(raw_manifest_file)) {
  manifest <- read.csv(raw_manifest_file, stringsAsFactors = FALSE)
  required_manifest <- c("model_id", "K_controls", "file")
  missing_manifest <- setdiff(required_manifest, names(manifest))
  if (length(missing_manifest) > 0L) {
    stop("Raw manifest is missing columns: ", paste(missing_manifest, collapse = ", "))
  }
  manifest <- manifest[!duplicated(manifest$file, fromLast = TRUE), , drop = FALSE]
  manifest <- manifest[manifest$model_id %in% current_model_ids, , drop = FALSE]
  manifest <- manifest[order(manifest$model_id, manifest$K_controls), , drop = FALSE]
  if (nrow(manifest) == 0L) stop("Raw manifest has no current-model chunks: ", raw_manifest_file)

  chunk_summaries <- vector("list", nrow(manifest))
  for (i in seq_len(nrow(manifest))) {
    chunk_file <- file.path(output_dir, manifest$file[i])
    if (!file.exists(chunk_file)) stop("Raw chunk listed in manifest was not found: ", chunk_file)
    raw <- prepare_raw(read_raw_chunk(chunk_file), source = chunk_file)
    chunk_summaries[[i]] <- summarize_raw(raw)
  }
  agg <- do.call(rbind, chunk_summaries)
} else {
  raw_file <- file.path(output_dir, args$input %||% "simulation_raw.csv")
  if (!file.exists(raw_file)) stop("Raw manifest not found: ", raw_manifest_file, "; raw file not found: ", raw_file)
  raw <- prepare_raw(read.csv(raw_file, stringsAsFactors = FALSE), source = raw_file)
  raw <- raw[raw$model_id %in% current_model_ids, , drop = FALSE]
  if (nrow(raw) == 0L) stop("Raw file has no current-model rows: ", raw_file)
  agg <- summarize_raw(raw)
}

agg <- agg[agg$model_id %in% current_model_ids, , drop = FALSE]
if (nrow(agg) == 0L) stop("No current-model simulation summaries were found.")
agg <- agg[order(agg$model_id, agg$regression, agg$family, agg$method, agg$K_controls), ]
write.csv(agg, summary_file, row.names = FALSE)
message("Wrote summary CSV: ", summary_file)
fmt <- function(x, digits = 3) {
  ifelse(is.na(x), "", formatC(x, format = "f", digits = digits))
}

table_K <- integer_arg(args$`table-K`, sort(unique(agg$K_controls)))
model_filter <- integer_arg(args$models, sort(intersect(unique(agg$model_id), current_model_ids)))
model_filter <- intersect(model_filter, current_model_ids)

cleanup_generated_tables <- function() {
  old <- list.files(tables_dir, pattern = "^tab-DGP.*\\.tex$", full.names = TRUE)
  if (length(old) > 0L) invisible(file.remove(old))
}
cleanup_generated_tables()

method_sets <- list(
  HC = c("HC0", "HC1", "HC2", "HC3", "HCP", "HCLOP"),
  CR = c("CR0", "CR1", "CR2", "CR3", "CRP", "CRLOP")
)
combined_methods <- c(method_sets$HC, method_sets$CR)

method_labels <- c(
  HC0 = "HC0", HC1 = "HC1", HC2 = "HC2", HC3 = "HC3",
  HCP = "HC$_+$", HCLOP = "HCLO$_+$",
  CR0 = "CR0", CR1 = "CR1", CR2 = "CR2", CR3 = "CR3",
  CRP = "CR$_+$", CRLOP = "CRLO$_+$"
)

stat_specs <- list(
  Coverage = list(column = "coverage", label = "Empirical coverage"),
  Length = list(column = "avg_interval_length", label = "Average interval length")
)

file_stem <- function(model_id, regression_name, stat_key, prefix = "tab") {
  paste0(prefix, "-DGP", as.integer(model_id), "-", regression_name, "-", stat_key)
}

make_combined_block <- function(data, regression_name, stat_key) {
  stat <- stat_specs[[stat_key]]
  dd <- data[data$regression == regression_name, ]
  dd <- dd[dd$method %in% combined_methods & dd$K_controls %in% table_K, ]
  if (nrow(dd) == 0L) return(character(0))
  dd <- dd[order(dd$K_controls, match(dd$method, combined_methods)), ]

  K_values <- sort(unique(dd$K_controls))
  out <- matrix(NA_real_, nrow = length(K_values), ncol = length(combined_methods),
                dimnames = list(as.character(K_values), combined_methods))
  leverage_col <- if (identical(regression_name, "short")) "avg_leverage_short" else "avg_leverage_long"
  leverage <- rep(NA_real_, length(K_values))
  names(leverage) <- as.character(K_values)
  for (i in seq_len(nrow(dd))) {
    out[as.character(dd$K_controls[i]), dd$method[i]] <- dd[[stat$column]][i]
    if (is.na(leverage[as.character(dd$K_controls[i])])) {
      leverage[as.character(dd$K_controls[i])] <- dd[[leverage_col]][i]
    }
  }

  align <- paste0(
    "rr",
    paste(rep("c", length(method_sets$HC)), collapse = ""),
    "@{\\hspace{0.8em}}c@{\\hspace{0.8em}}",
    paste(rep("c", length(method_sets$CR)), collapse = "")
  )
  hc_header <- unname(method_labels[method_sets$HC])
  cr_header <- unname(method_labels[method_sets$CR])

  lines <- c(
    paste0("\\begin{tabular}{", align, "}"),
    "\\hline\\hline",
    paste(
      paste(c("", "", sprintf("\\multicolumn{%d}{c}{Heteroskedasticity Robust Methods}", length(method_sets$HC)),
              "", sprintf("\\multicolumn{%d}{c}{Cluster Robust Methods}", length(method_sets$CR))), collapse = " & "),
      "\\\\"
    ),
    sprintf("\\cline{3-%d}\\cline{%d-%d}",
            2L + length(method_sets$HC),
            4L + length(method_sets$HC),
            3L + length(method_sets$HC) + length(method_sets$CR)),
    paste(paste(c("$K_n^z$", "$\\mathcal{M}_n$", hc_header, "", cr_header), collapse = " & "), "\\\\"),
    "\\hline"
  )

  for (k in K_values) {
    hc_values <- fmt(out[as.character(k), method_sets$HC])
    cr_values <- fmt(out[as.character(k), method_sets$CR])
    row <- c(k, fmt(leverage[as.character(k)]), hc_values, "", cr_values)
    lines <- c(lines, paste(paste(row, collapse = " & "), "\\\\"))
  }

  c(lines, "\\hline", "\\end{tabular}")
}

make_table <- function(data, model_id, regression_name, stat_key) {
  block <- make_combined_block(data, regression_name, stat_key)
  if (length(block) == 0L) return(invisible(NULL))

  scenario <- unique(data[, c("model_id", "error_dependence", "regressor_configuration")])
  comment <- paste0("% DGP ", model_id, "; ", stat_specs[[stat_key]]$label,
                    "; combined HC and CR estimators; ", regression_name, " regression; ",
                    scenario$error_dependence[1], "; ", scenario$regressor_configuration[1])
  lines <- c("% Generated by CGJN_2026_ManyCovsCluster--simuls--tables.R", comment, block)

  file <- file.path(tables_dir, paste0(file_stem(model_id, regression_name, stat_key, "tab"), ".tex"))
  writeLines(lines, file)
  message("Wrote LaTeX table: ", file)
  invisible(file)
}

scenarios <- unique(agg[, c("model_id", "error_dependence", "regressor_configuration")])
scenarios <- scenarios[scenarios$model_id %in% model_filter, ]
scenarios <- scenarios[order(scenarios$model_id), ]

for (i in seq_len(nrow(scenarios))) {
  sc <- scenarios[i, ]
  data_sc <- agg[agg$model_id == sc$model_id, ]
  for (regression_name in c("short", "long")) {
    for (stat_key in names(stat_specs)) {
      make_table(data_sc, sc$model_id, regression_name, stat_key)
    }
  }
}
