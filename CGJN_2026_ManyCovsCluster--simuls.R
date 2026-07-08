################################################################################
# CGJN_2026_ManyCovsCluster--simuls.R
#
# Monte Carlo simulations for
# "Cluster Robust Inference in Linear Regression Models with Many Covariates".
#
# This script writes raw, replication-level simulation output to output/.
# The companion scripts read those raw outputs and produce paper tables/figures.
################################################################################

if (!tolower(Sys.getenv("CGJN_SIMULS_SOURCE_ONLY")) %in% c("1", "true", "yes", "y")) rm(list = ls(all.names = TRUE))

################################################################################
# Command line and paths
################################################################################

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

split_arg <- function(x, default) {
  if (is.null(x) || identical(x, "all")) return(default)
  trimws(strsplit(x, ",", fixed = TRUE)[[1]])
}

logical_arg <- function(x, default = FALSE) {
  if (is.null(x)) return(default)
  tolower(as.character(x)) %in% c("1", "true", "t", "yes", "y")
}

integer_arg <- function(x, default) {
  if (is.null(x)) return(default)
  as.integer(strsplit(as.character(x), ",", fixed = TRUE)[[1]])
}

cores_arg <- function(x, default = 1L) {
  if (is.null(x)) return(default)
  if (tolower(as.character(x)) %in% c("max", "all")) {
    return(max(1L, parallel::detectCores(logical = TRUE) - 1L))
  }
  max(1L, as.integer(x))
}

args <- parse_args()
arg <- function(name) args[[name, exact = TRUE]]
repo_dir <- script_dir()
output_dir <- file.path(repo_dir, "output")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

config <- list(
  S = as.integer(arg("S") %||% 5000),
  seed = as.integer(arg("seed") %||% 666),
  n = as.integer(arg("n") %||% 600),
  beta = as.numeric(arg("beta") %||% 1),
  alpha = as.numeric(arg("alpha") %||% 0.05),
  include_hadamard = logical_arg(arg("include-hadamard"), TRUE),
  hadamard_solver = as.character(arg("hadamard-solver") %||% "auto"),
  hadamard_tol = as.numeric(arg("hadamard-tol") %||% 1e-8),
  hadamard_maxit = as.integer(arg("hadamard-maxit") %||% 500L),
  append = logical_arg(arg("append"), FALSE),
  families = toupper(split_arg(arg("families"), c("CR", "HC"))),
  x_variance_power = 4,
  c_u = 2^10,
  continuous_high_pi = 0.05,
  continuous_high_nu2 = 36,
  rho = 0.9,
  p_xi = 0.9,
  rho_x_independent = 0,
  rho_x_clustered = 0.9,
  cluster_size = 6L,
  cores = cores_arg(arg("cores"), 1L),
  pop_clusters = 6000L,
  raw_dir = file.path(output_dir, arg("raw-dir") %||% "raw"),
  manifest_file = file.path(output_dir, arg("manifest") %||% "raw_manifest.csv")
)
if (config$cluster_size < 2L) stop("cluster-size must be at least two")
if (config$continuous_high_pi < 0 || config$continuous_high_pi > 1) stop("continuous-high-pi must be between zero and one")
if (config$continuous_high_nu2 <= 0) stop("continuous-high-nu2 must be positive")
if (!config$hadamard_solver %in% c("auto", "dense", "cg")) stop("hadamard-solver must be auto, dense, or cg")
if (config$hadamard_tol <= 0) stop("hadamard-tol must be positive")
if (config$hadamard_maxit < 1L) stop("hadamard-maxit must be positive")
dir.create(config$raw_dir, showWarnings = FALSE, recursive = TRUE)


set.seed(config$seed)
qcrit <- qnorm(1 - config$alpha / 2)

################################################################################
# Paper DGP helpers
################################################################################

paper_regressor_specs <- function() {
  data.frame(
    regressor_configuration = c("continuous_low", "continuous_high"),
    covariate_type = c("continuous", "continuous"),
    leverage_design = c("low", "high"),
    pi = c(0, config$continuous_high_pi),
    nu1 = c(1, 1),
    nu2 = c(NA, config$continuous_high_nu2),
    stringsAsFactors = FALSE
  )
}

paper_model_specs <- function() {
  data.frame(
    model_id = seq_len(4L),
    error_dependence = c("independent", "independent", "clustered", "clustered"),
    regressor_configuration = c("continuous_low", "continuous_high",
                                "continuous_low", "continuous_high"),
    stringsAsFactors = FALSE
  )
}

paper_spec <- function(regressor_configuration) {
  specs <- paper_regressor_specs()
  hit <- specs[specs$regressor_configuration == regressor_configuration, , drop = FALSE]
  if (nrow(hit) != 1L) stop("Unknown regressor configuration: ", regressor_configuration)
  hit
}

simulation_model_id <- function(error_dependence, regressor_configuration) {
  specs <- paper_model_specs()
  hit <- specs[specs$error_dependence == error_dependence &
                 specs$regressor_configuration == regressor_configuration, , drop = FALSE]
  if (nrow(hit) != 1L) {
    stop("Unknown DGP combination: ", error_dependence, ", ", regressor_configuration)
  }
  hit$model_id
}

make_cluster <- function(n, cluster_size = config$cluster_size) {
  if (n %% cluster_size != 0L) stop("n must be divisible by cluster-size")
  rep(seq_len(n / cluster_size), each = cluster_size)
}

effective_groups <- function() {
  config$n / config$cluster_size
}

control_size_index <- function(control_size) {
  K_controls <- attr(control_size, "K_controls", exact = TRUE)
  if (is.null(K_controls) || K_controls == 0L) return(rep(0, length(control_size)))
  as.numeric(control_size) * K_controls / effective_groups()
}

draw_controls <- function(n, K_controls, regressor_configuration) {
  spec <- paper_spec(regressor_configuration)
  if (K_controls == 0L) {
    control_size <- rep(0, n)
    attr(control_size, "K_controls") <- K_controls
    return(list(
      Z = matrix(numeric(0), nrow = n, ncol = 0L),
      control_size = control_size,
      spec = spec
    ))
  }

  if (identical(spec$covariate_type, "continuous")) {
    pi <- spec$pi
    nu1 <- spec$nu1
    nu2 <- ifelse(is.na(spec$nu2), spec$nu1, spec$nu2)
    high <- matrix(stats::runif(n * K_controls) < pi, nrow = n)
    variances <- ifelse(high, nu2, nu1)
    Z <- matrix(stats::rnorm(n * K_controls), nrow = n) * sqrt(variances)
    nu_z <- (1 - pi) * nu1 + pi * nu2
    control_size <- rowSums(Z^2) / (K_controls * nu_z)
  } else {
    stop("Unknown covariate type: ", spec$covariate_type)
  }

  control_size <- as.numeric(control_size)
  attr(control_size, "K_controls") <- K_controls
  list(Z = Z, control_size = control_size, spec = spec)
}

short_leverage_index <- function(W) {
  if (is.null(W)) stop("W is required for leverage-based variance shapes")
  Q <- qr.Q(qr(W))
  diag_M <- pmax(1 - rowSums(Q^2), sqrt(.Machine$double.eps))
  1 - diag_M
}

sigma_x_base <- function(control_size) {
  control_index <- control_size_index(control_size)
  1 + control_index^config$x_variance_power
}

sigma_u_base <- function(X, control_size) {
  control_index <- control_size_index(control_size)
  hetero_index <- X^2 * (1 + control_index)
  (1 + pmin(pmax(hetero_index, 0), config$c_u))^2
}

estimate_scale_constants <- function(K_controls, regressor_configuration, pop_clusters) {
  n_pop <- config$cluster_size * pop_clusters
  controls <- draw_controls(n_pop, K_controls, regressor_configuration)
  sx_base <- sigma_x_base(controls$control_size)
  varkappa_x <- 1 / mean(sx_base)
  X <- sqrt(varkappa_x * sx_base) * stats::rnorm(n_pop)
  su_base <- sigma_u_base(X, controls$control_size)
  varkappa_u <- 1 / mean(su_base)
  c(varkappa_x = varkappa_x, varkappa_u = varkappa_u)
}

get_scale_constants <- function(K_controls, regressor_configuration) {
  cache_file <- file.path(output_dir, "paper_population_constants_cache.csv")
  spec <- paper_spec(regressor_configuration)
  same_value <- function(x, y) {
    (is.na(x) & is.na(y)) | (!is.na(x) & !is.na(y) & x == y)
  }
  if (file.exists(cache_file)) {
    cache <- read.csv(cache_file, stringsAsFactors = FALSE)
    for (nm in c("pi", "nu1", "nu2")) {
      if (!nm %in% names(cache)) cache[[nm]] <- NA_real_
    }
    for (nm in c("cluster_size", "x_variance_power", "effective_groups")) {
      if (!nm %in% names(cache)) cache[[nm]] <- NA_real_
    }
    if (!"cache_version" %in% names(cache)) cache[["cache_version"]] <- NA_character_
  } else {
    cache <- data.frame()
  }

  if (nrow(cache) > 0L) {
    hit_index <- cache$K_controls == K_controls &
      cache$regressor_configuration == regressor_configuration &
      cache$cache_version == "paper_dgp_1" &
      cache$c_u == config$c_u &
      cache$x_variance_power == config$x_variance_power &
      cache$cluster_size == config$cluster_size &
      cache$effective_groups == effective_groups() &
      cache$pop_clusters == config$pop_clusters &
      same_value(cache$pi, spec$pi) &
      same_value(cache$nu1, spec$nu1) &
      same_value(cache$nu2, spec$nu2)
    hit <- cache[hit_index %in% TRUE, , drop = FALSE]
    if (nrow(hit) == 1L && all(is.finite(c(hit$varkappa_x, hit$varkappa_u)))) {
      return(c(varkappa_x = hit$varkappa_x, varkappa_u = hit$varkappa_u))
    }
  }
  message("Estimating scale constants: regressors=", regressor_configuration,
          ", K_controls=", K_controls,
          ", pop_clusters=", config$pop_clusters)
  constants <- estimate_scale_constants(K_controls, regressor_configuration, config$pop_clusters)
  new_row <- data.frame(
    K_controls = K_controls,
    regressor_configuration = regressor_configuration,
    cache_version = "paper_dgp_1",
    c_u = config$c_u,
    x_variance_power = config$x_variance_power,
    pi = spec$pi,
    nu1 = spec$nu1,
    nu2 = spec$nu2,
    cluster_size = config$cluster_size,
    effective_groups = effective_groups(),
    pop_clusters = config$pop_clusters,
    varkappa_x = constants[["varkappa_x"]],
    varkappa_u = constants[["varkappa_u"]],
    stringsAsFactors = FALSE
  )
  if (nrow(cache) == 0L && ncol(cache) == 0L) {
    cache <- new_row[FALSE, , drop = FALSE]
  }
  all_names <- union(names(cache), names(new_row))
  for (nm in setdiff(all_names, names(cache))) cache[[nm]] <- rep(NA, nrow(cache))
  for (nm in setdiff(all_names, names(new_row))) new_row[[nm]] <- NA
  cache <- rbind(cache[all_names], new_row[all_names])
  write.csv(cache, cache_file, row.names = FALSE)
  constants
}

draw_cluster_component <- function(cluster, error_dependence) {
  n <- length(cluster)
  if (identical(error_dependence, "independent")) return(rep(0, n))
  if (!identical(error_dependence, "clustered")) stop("Unknown error dependence: ", error_dependence)

  groups <- split(seq_len(n), cluster)
  out <- numeric(n)
  for (idx in groups) {
    if (length(idx) != config$cluster_size) stop("All clusters must have size cluster-size")
    xi1 <- stats::rnorm(1)
    e2 <- stats::rnorm(1)
    xi2 <- config$rho * xi1 + sqrt(1 - config$rho^2) * e2
    split_point <- ceiling(length(idx) / 2)
    out[idx] <- c(rep(xi1, split_point), rep(xi2, length(idx) - split_point))
  }
  out
}

rho_x_for_dependence <- function(error_dependence) {
  if (identical(error_dependence, "independent")) return(config$rho_x_independent)
  if (identical(error_dependence, "clustered")) return(config$rho_x_clustered)
  stop("Unknown error dependence: ", error_dependence)
}

draw_target_regressor <- function(sigma_x2, cluster, error_dependence) {
  rho_x <- rho_x_for_dependence(error_dependence)
  if (rho_x < 0 || rho_x > 1) stop("rho_x must be between zero and one")
  eta_g <- stats::rnorm(length(unique(cluster)))[cluster]
  eta_i <- stats::rnorm(length(cluster))
  sqrt(sigma_x2) * (sqrt(rho_x) * eta_g + sqrt(1 - rho_x) * eta_i)
}

gen_linear_dgp <- function(regressor_configuration, error_dependence, K_controls,
                           beta = 1, n_target = 600L, constants = NULL) {
  cluster <- make_cluster(n_target, config$cluster_size)
  n <- length(cluster)
  G <- length(unique(cluster))
  controls <- draw_controls(n, K_controls, regressor_configuration)
  W <- cbind(1, controls$Z)

  model_id <- simulation_model_id(error_dependence, regressor_configuration)
  if (is.null(constants)) constants <- get_scale_constants(K_controls, regressor_configuration)

  sx_base <- sigma_x_base(controls$control_size)
  sigma_x2 <- constants[["varkappa_x"]] * sx_base
  rho_x <- rho_x_for_dependence(error_dependence)
  X <- draw_target_regressor(sigma_x2, cluster, error_dependence)

  su_base <- sigma_u_base(X, controls$control_size)
  sigma_u2 <- constants[["varkappa_u"]] * su_base
  sigma_u <- sqrt(sigma_u2)
  eps <- stats::rnorm(n)

  if (identical(error_dependence, "clustered")) {
    p_eps <- sqrt(1 - config$p_xi^2)
    common <- draw_cluster_component(cluster, error_dependence)
    U <- sigma_u * (config$p_xi * common + p_eps * eps)
  } else if (identical(error_dependence, "independent")) {
    U <- sigma_u * eps
  } else {
    stop("Unknown error dependence: ", error_dependence)
  }

  Y <- beta * X + U
  spec <- controls$spec

  list(
    Y = as.numeric(Y),
    X = as.numeric(X),
    W = W,
    U = as.numeric(U),
    cluster = cluster,
    model_id = model_id,
    T_max = config$cluster_size,
    G = G,
    K_total = ncol(W),
    K_controls = K_controls,
    regressor_configuration = regressor_configuration,
    covariate_type = spec$covariate_type,
    leverage_design = spec$leverage_design,
    pi = spec$pi,
    nu1 = spec$nu1,
    nu2 = spec$nu2,
    error_dependence = error_dependence,
    rho_x = rho_x,
    varkappa_x = constants[["varkappa_x"]],
    varkappa_u = constants[["varkappa_u"]]
  )
}

################################################################################
# Linear algebra helpers
################################################################################

sym <- function(A) (A + t(A)) / 2

residual_maker <- function(A) {
  qrA <- qr(A)
  rank <- qrA$rank
  if (rank == 0L) {
    M <- diag(nrow(A))
  } else {
    Q <- qr.Q(qrA, complete = FALSE)[, seq_len(rank), drop = FALSE]
    M <- diag(nrow(A)) - tcrossprod(Q)
  }
  list(M = sym(M), rank = rank)
}

matrix_ginv <- function(A, tol = 1e-10) {
  A <- as.matrix(A)
  s <- svd(A)
  keep <- s$d > tol * max(1, max(s$d))
  if (!any(keep)) return(matrix(0, nrow(A), ncol(A)))
  s$v[, keep, drop = FALSE] %*% (t(s$u[, keep, drop = FALSE]) / s$d[keep])
}

matrix_inv <- function(A, tol = 1e-10) {
  A <- as.matrix(A)
  tryCatch(solve(A), error = function(e) matrix_ginv(A, tol = tol))
}

matrix_inv_sqrt <- function(A, tol = 1e-10) {
  A <- sym(as.matrix(A))
  ee <- eigen(A, symmetric = TRUE)
  vals <- pmax(ee$values, 0)
  keep <- vals > tol * max(1, max(vals))
  if (!any(keep)) return(matrix(0, nrow(A), ncol(A)))
  ee$vectors[, keep, drop = FALSE] %*% diag(1 / sqrt(vals[keep]), sum(keep)) %*% t(ee$vectors[, keep, drop = FALSE])
}

solve_invertible_vec <- function(A, b) {
  out <- tryCatch(solve(A, b), error = function(e) NULL)
  failed <- is.null(out) || any(!is.finite(out))
  list(
    value = if (failed) rep(NA_real_, length(b)) else as.numeric(out),
    failed = failed
  )
}

star_matrix <- function(M, groups) {
  block_sizes <- vapply(groups, function(idx) as.integer(length(idx)^2), integer(1))
  starts <- cumsum(c(1L, head(block_sizes, -1L)))
  total <- sum(block_sizes)
  out <- matrix(0, total, total)
  for (g in seq_along(groups)) {
    rg <- starts[g]:(starts[g] + block_sizes[g] - 1L)
    ig <- groups[[g]]
    for (h in seq_along(groups)) {
      rh <- starts[h]:(starts[h] + block_sizes[h] - 1L)
      ih <- groups[[h]]
      out[rg, rh] <- kronecker(M[ig, ih, drop = FALSE], M[ig, ih, drop = FALSE])
    }
  }
  out
}

relative_residual <- function(Ax, b) {
  sqrt(sum((Ax - b)^2)) / max(1, sqrt(sum(b^2)))
}

solve_chol_vec <- function(A, b, tol = config$hadamard_tol) {
  A <- sym(A)
  out <- tryCatch({
    R <- chol(A)
    y <- forwardsolve(t(R), b)
    x <- backsolve(R, y)
    failed <- any(!is.finite(x)) || relative_residual(as.numeric(A %*% x), b) > max(100 * tol, 1e-10)
    list(value = as.numeric(x), failed = failed)
  }, error = function(e) NULL)

  if (!is.null(out) && !out$failed) return(out)
  solve_invertible_vec(A, b)
}

pcg_solve <- function(matvec, b, precond = NULL, tol = config$hadamard_tol,
                      maxit = config$hadamard_maxit) {
  n <- length(b)
  x <- numeric(n)
  r <- b
  norm_b <- sqrt(sum(b^2))
  if (!is.finite(norm_b)) return(list(value = rep(NA_real_, n), failed = TRUE, iterations = 0L, relres = Inf))
  if (norm_b == 0) return(list(value = x, failed = FALSE, iterations = 0L, relres = 0))

  z <- if (is.null(precond)) r else precond(r)
  if (any(!is.finite(z))) return(list(value = rep(NA_real_, n), failed = TRUE, iterations = 0L, relres = Inf))
  p <- z
  rz <- sum(r * z)
  if (!is.finite(rz) || rz <= 0) return(list(value = rep(NA_real_, n), failed = TRUE, iterations = 0L, relres = Inf))

  relres <- sqrt(sum(r^2)) / norm_b
  for (iter in seq_len(maxit)) {
    Ap <- matvec(p)
    denom <- sum(p * Ap)
    if (!is.finite(denom) || denom <= 0) {
      return(list(value = rep(NA_real_, n), failed = TRUE, iterations = iter, relres = relres))
    }
    alpha <- rz / denom
    x <- x + alpha * p
    r <- r - alpha * Ap
    relres <- sqrt(sum(r^2)) / norm_b
    if (!is.finite(relres)) {
      return(list(value = rep(NA_real_, n), failed = TRUE, iterations = iter, relres = Inf))
    }
    if (relres <= tol) {
      return(list(value = as.numeric(x), failed = FALSE, iterations = iter, relres = relres))
    }
    z <- if (is.null(precond)) r else precond(r)
    if (any(!is.finite(z))) {
      return(list(value = rep(NA_real_, n), failed = TRUE, iterations = iter, relres = relres))
    }
    rz_new <- sum(r * z)
    if (!is.finite(rz_new) || rz_new <= 0) {
      return(list(value = rep(NA_real_, n), failed = TRUE, iterations = iter, relres = relres))
    }
    beta <- rz_new / rz
    p <- z + beta * p
    rz <- rz_new
  }

  list(value = as.numeric(x), failed = TRUE, iterations = maxit, relres = relres)
}

cr_hadamard_operator <- function(M, groups) {
  G <- length(groups)
  sizes <- vapply(groups, length, integer(1))
  block_sizes <- sizes^2
  starts <- cumsum(c(1L, head(block_sizes, -1L)))
  total <- sum(block_sizes)

  M_blocks <- vector("list", G)
  M_diag_inv <- vector("list", G)
  for (g in seq_len(G)) {
    ig <- groups[[g]]
    M_blocks[[g]] <- vector("list", G)
    for (h in seq_len(G)) {
      M_blocks[[g]][[h]] <- M[ig, groups[[h]], drop = FALSE]
    }
    M_diag_inv[[g]] <- matrix_inv(M_blocks[[g]][[g]])
  }

  unpack <- function(v) {
    lapply(seq_len(G), function(g) {
      rg <- starts[g]:(starts[g] + block_sizes[g] - 1L)
      matrix(v[rg], nrow = sizes[g], ncol = sizes[g])
    })
  }
  pack <- function(blocks) {
    out <- numeric(total)
    for (g in seq_len(G)) {
      rg <- starts[g]:(starts[g] + block_sizes[g] - 1L)
      out[rg] <- as.vector(blocks[[g]])
    }
    out
  }

  matvec <- function(v) {
    x_blocks <- unpack(v)
    out_blocks <- lapply(sizes, function(s) matrix(0, s, s))
    for (h in seq_len(G)) {
      Xh <- x_blocks[[h]]
      for (g in seq_len(G)) {
        B <- M_blocks[[g]][[h]]
        out_blocks[[g]] <- out_blocks[[g]] + tcrossprod(B %*% Xh, B)
      }
    }
    pack(out_blocks)
  }

  precond <- function(v) {
    r_blocks <- unpack(v)
    out_blocks <- vector("list", G)
    for (g in seq_len(G)) {
      A <- M_diag_inv[[g]]
      out_blocks[[g]] <- A %*% r_blocks[[g]] %*% t(A)
    }
    pack(out_blocks)
  }

  list(matvec = matvec, precond = precond, total = total)
}

solve_hadamard_hc <- function(M, b) {
  A <- M * M
  if (identical(config$hadamard_solver, "dense")) return(solve_invertible_vec(A, b))
  solve_chol_vec(A, b)
}

solve_hadamard_cr <- function(M, groups, b) {
  if (identical(config$hadamard_solver, "dense")) {
    return(solve_invertible_vec(star_matrix(M, groups), b))
  }

  op <- cr_hadamard_operator(M, groups)
  out <- pcg_solve(op$matvec, b, op$precond,
                   tol = config$hadamard_tol,
                   maxit = config$hadamard_maxit)
  if (!out$failed) return(out)

  fallback <- pcg_solve(op$matvec, b, NULL,
                        tol = config$hadamard_tol,
                        maxit = max(2L * config$hadamard_maxit, 1000L))
  if (!fallback$failed) return(fallback)

  if (identical(config$hadamard_solver, "auto") && op$total <= 1500L) {
    return(solve_invertible_vec(star_matrix(M, groups), b))
  }

  out
}

################################################################################
# Variance estimators
################################################################################

method_row <- function(method, variance, beta_hat, beta_true, negative_raw = FALSE,
                       hadamard_fail = FALSE, not_psd_raw = FALSE) {
  se <- if (is.finite(variance) && variance >= 0) sqrt(variance) else NA_real_
  estimation_error <- beta_hat - beta_true
  if (is.finite(se) && is.finite(estimation_error)) {
    t_stat <- if (se > 0) estimation_error / se else if (estimation_error == 0) 0 else sign(estimation_error) * Inf
    cover <- as.integer(abs(estimation_error) <= qcrit * se)
  } else {
    t_stat <- NA_real_
    cover <- NA_integer_
  }
  data.frame(
    method = method,
    variance = variance,
    se = se,
    t_stat = t_stat,
    cover = cover,
    interval_length = 2 * qcrit * se,
    negative_raw = as.integer(isTRUE(negative_raw)),
    hadamard_fail = as.integer(isTRUE(hadamard_fail)),
    not_psd_raw = as.integer(isTRUE(not_psd_raw)),
    stringsAsFactors = FALSE
  )
}

positive_part <- function(variance) {
  if (is.finite(variance)) max(variance, 0) else NA_real_
}

variance_cr_family <- function(q, e, y, cluster, M, n, rank_adjust, beta_hat, beta_true,
                               include_hadamard = TRUE) {
  groups <- split(seq_along(cluster), cluster)
  G <- length(groups)
  rows <- list()

  contrib0 <- vapply(groups, function(idx) sum(q[idx] * e[idx])^2, numeric(1))
  v0 <- sum(contrib0)
  rows[["CR0"]] <- method_row("CR0", v0, beta_hat, beta_true)

  f_cr1 <- if (G > 1 && n > rank_adjust) G / (G - 1) * (n - 1) / (n - rank_adjust) else NA_real_
  rows[["CR1"]] <- method_row("CR1", f_cr1 * v0, beta_hat, beta_true)

  c2 <- c3 <- clo <- numeric(G)
  for (g in seq_along(groups)) {
    idx <- groups[[g]]
    Mgg <- M[idx, idx, drop = FALSE]
    inv_M <- matrix_inv(Mgg)
    inv_sqrt_M <- matrix_inv_sqrt(Mgg)
    e2 <- as.numeric(inv_sqrt_M %*% e[idx])
    e3 <- as.numeric(inv_M %*% e[idx])
    c2[g] <- sum(q[idx] * e2)^2
    c3[g] <- sum(q[idx] * e3)^2
    clo[g] <- sum(q[idx] * y[idx]) * sum(q[idx] * e3)
  }

  v2 <- sum(c2)
  v3 <- sum(c3)
  vlo_raw <- sum(clo)
  vlo_not_psd <- is.finite(vlo_raw) && vlo_raw < 0
  vlo_plus <- positive_part(vlo_raw)

  rows[["CR2"]] <- method_row("CR2", v2, beta_hat, beta_true)
  rows[["CR3"]] <- method_row("CR3", v3, beta_hat, beta_true)
  rows[["CRLO"]] <- method_row("CRLO", vlo_raw, beta_hat, beta_true, negative_raw = vlo_not_psd,
                                not_psd_raw = vlo_not_psd)
  rows[["CRLOP"]] <- method_row("CRLOP", vlo_plus, beta_hat, beta_true,
                                 negative_raw = vlo_not_psd,
                                 not_psd_raw = vlo_not_psd)

  if (include_hadamard) {
    z <- unlist(lapply(groups, function(idx) as.vector(e[idx] %o% e[idx])), use.names = FALSE)
    a <- unlist(lapply(groups, function(idx) as.vector(q[idx] %o% q[idx])), use.names = FALSE)
    solved <- solve_hadamard_cr(M, groups, z)
    vcr <- if (solved$failed) NA_real_ else sum(a * solved$value)
    vcr_not_psd <- is.finite(vcr) && vcr < 0
    rows[["CR"]] <- method_row("CR", vcr, beta_hat, beta_true,
                                negative_raw = vcr_not_psd,
                                hadamard_fail = solved$failed)
    rows[["CRP"]] <- method_row("CRP", positive_part(vcr), beta_hat, beta_true,
                                 negative_raw = vcr_not_psd,
                                 hadamard_fail = solved$failed,
                                 not_psd_raw = vcr_not_psd)
  }

  do.call(rbind, rows)
}

variance_hc_family <- function(q, e, y, M, n, rank_adjust, beta_hat, beta_true,
                               include_hadamard = TRUE) {
  rows <- list()
  diag_M <- pmax(diag(M), sqrt(.Machine$double.eps))

  v0 <- sum(q^2 * e^2)
  rows[["HC0"]] <- method_row("HC0", v0, beta_hat, beta_true)

  f_hc1 <- if (n > rank_adjust) n / (n - rank_adjust) else NA_real_
  rows[["HC1"]] <- method_row("HC1", f_hc1 * v0, beta_hat, beta_true)
  rows[["HC2"]] <- method_row("HC2", sum(q^2 * e^2 / diag_M), beta_hat, beta_true)
  rows[["HC3"]] <- method_row("HC3", sum(q^2 * e^2 / diag_M^2), beta_hat, beta_true)

  hlo <- q^2 * y * e / diag_M
  vhlo_raw <- sum(hlo)
  vhlo_not_psd <- is.finite(vhlo_raw) && vhlo_raw < 0
  rows[["HCLO"]] <- method_row("HCLO", vhlo_raw, beta_hat, beta_true,
                                negative_raw = vhlo_not_psd,
                                not_psd_raw = vhlo_not_psd)
  rows[["HCLOP"]] <- method_row("HCLOP", positive_part(vhlo_raw), beta_hat, beta_true,
                                 negative_raw = vhlo_not_psd,
                                 not_psd_raw = vhlo_not_psd)

  if (include_hadamard) {
    solved <- solve_hadamard_hc(M, e^2)
    vhc <- if (solved$failed) NA_real_ else sum(q^2 * solved$value)
    vhc_not_psd <- is.finite(vhc) && vhc < 0
    rows[["HC"]] <- method_row("HC", vhc, beta_hat, beta_true,
                                negative_raw = vhc_not_psd,
                                hadamard_fail = solved$failed)
    rows[["HCP"]] <- method_row("HCP", positive_part(vhc), beta_hat, beta_true,
                                 negative_raw = vhc_not_psd,
                                 hadamard_fail = solved$failed,
                                 not_psd_raw = vhc_not_psd)
  }

  do.call(rbind, rows)
}

fit_short <- function(Y, X, W, cluster, beta_true, include_hadamard, families = c("CR", "HC")) {
  rmW <- residual_maker(W)
  M <- rmW$M
  xt <- as.numeric(M %*% X)
  yt <- as.numeric(M %*% Y)
  xx <- sum(xt^2)
  beta_hat <- sum(xt * yt) / xx
  e <- yt - xt * beta_hat
  q <- xt / xx

  out_list <- list()
  if ("CR" %in% families) {
    cr <- variance_cr_family(q, e, Y, cluster, M, length(Y), rmW$rank, beta_hat, beta_true, include_hadamard)
    cr$family <- "CR"; cr$regression <- "short"
    out_list[["CR"]] <- cr
  }
  if ("HC" %in% families) {
    hc <- variance_hc_family(q, e, Y, M, length(Y), rmW$rank, beta_hat, beta_true, include_hadamard)
    hc$family <- "HC"; hc$regression <- "short"
    out_list[["HC"]] <- hc
  }
  out <- do.call(rbind, out_list)
  attr(out, "beta_hat") <- beta_hat
  attr(out, "rank") <- rmW$rank
  attr(out, "leverage") <- 1 - min(diag(M))
  out
}

fit_long <- function(Y, X, W, cluster, beta_true, include_hadamard, families = c("CR", "HC")) {
  Z <- cbind(X, W)
  rmZ <- residual_maker(Z)
  M <- rmZ$M
  bread <- matrix_inv(crossprod(Z))
  coef <- as.numeric(bread %*% crossprod(Z, Y))
  beta_hat <- coef[1]
  e <- as.numeric(Y - Z %*% coef)
  q <- as.numeric(Z %*% bread[, 1])

  out_list <- list()
  if ("CR" %in% families) {
    cr <- variance_cr_family(q, e, Y, cluster, M, length(Y), rmZ$rank, beta_hat, beta_true, include_hadamard)
    cr$family <- "CR"; cr$regression <- "long"
    out_list[["CR"]] <- cr
  }
  if ("HC" %in% families) {
    hc <- variance_hc_family(q, e, Y, M, length(Y), rmZ$rank, beta_hat, beta_true, include_hadamard)
    hc$family <- "HC"; hc$regression <- "long"
    out_list[["HC"]] <- hc
  }
  out <- do.call(rbind, out_list)
  attr(out, "beta_hat") <- beta_hat
  attr(out, "rank") <- rmZ$rank
  attr(out, "leverage") <- 1 - min(diag(M))
  out
}

################################################################################
# Simulation driver
################################################################################

append_csv <- function(x, file) {
  write.table(x, file = file, sep = ",", row.names = FALSE,
              col.names = !file.exists(file), append = file.exists(file), qmethod = "double")
}

raw_chunk_file <- function(model_id, K_controls) {
  file.path(config$raw_dir, sprintf("DGP%02d_K%03d.csv.gz", as.integer(model_id), as.integer(K_controls)))
}

write_raw_chunk <- function(x, file) {
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  con <- gzfile(file, open = "wt")
  on.exit(close(con), add = TRUE)
  write.csv(x, con, row.names = FALSE)
}

clear_raw_chunks <- function() {
  chunks <- Sys.glob(file.path(config$raw_dir, "*.csv.gz"))
  if (length(chunks) > 0L) unlink(chunks)
}
replication_seed <- function(scenario_id, K_controls, simulation) {
  as.integer((config$seed + 1000003L * scenario_id + 1009L * K_controls + simulation) %%
               .Machine$integer.max)
}

run_replication <- function(s, scenario, K_controls, constants) {
  set.seed(replication_seed(scenario$scenario_id, K_controls, s))
  dgp <- gen_linear_dgp(
    regressor_configuration = scenario$regressor_configuration,
    error_dependence = scenario$error_dependence,
    K_controls = K_controls,
    beta = config$beta,
    n_target = config$n,
    constants = constants
  )

  short <- fit_short(dgp$Y, dgp$X, dgp$W, dgp$cluster, config$beta, config$include_hadamard, config$families)
  long <- fit_long(dgp$Y, dgp$X, dgp$W, dgp$cluster, config$beta, config$include_hadamard, config$families)
  estimates <- rbind(short, long)

  estimates$simulation <- s
  estimates$scenario_id <- scenario$scenario_id
  estimates$model_id <- dgp$model_id
  estimates$n <- length(dgp$Y)
  estimates$G <- dgp$G
  estimates$T_max <- dgp$T_max
  estimates$K_controls <- dgp$K_controls
  estimates$K_total <- dgp$K_total
  estimates$cluster_size <- paste0("homogeneous_", dgp$T_max)
  estimates$error_dependence <- dgp$error_dependence
  estimates$regressor_configuration <- dgp$regressor_configuration
  estimates$covariate_type <- dgp$covariate_type
  estimates$leverage_design <- dgp$leverage_design
  estimates$error_distribution <- "gaussian"
  estimates$pi <- dgp$pi
  estimates$nu1 <- dgp$nu1
  estimates$nu2 <- dgp$nu2
  estimates$rho_x <- dgp$rho_x
  estimates$varkappa_x <- dgp$varkappa_x
  estimates$varkappa_u <- dgp$varkappa_u
  estimates$rank_short <- attr(short, "rank")
  estimates$rank_long <- attr(long, "rank")
  estimates$leverage_short <- attr(short, "leverage")
  estimates$leverage_long <- attr(long, "leverage")
  estimates$beta_hat_short <- attr(short, "beta_hat")
  estimates$beta_hat_long <- attr(long, "beta_hat")
  estimates
}

run_replications <- function(sims, scenario, K_controls, constants, worker_cluster = NULL) {
  if (is.null(worker_cluster)) {
    return(lapply(sims, run_replication, scenario = scenario,
                  K_controls = K_controls, constants = constants))
  }
  parallel::parLapply(worker_cluster, sims, run_replication, scenario = scenario,
                      K_controls = K_controls, constants = constants)
}

if (!logical_arg(arg("source-only"), FALSE) && !tolower(Sys.getenv("CGJN_SIMULS_SOURCE_ONLY")) %in% c("1", "true", "yes", "y")) {

regressor_configurations <- split_arg(arg("regressors") %||% arg("covariates"),
                                      paper_regressor_specs()$regressor_configuration)
error_dependences <- split_arg(arg("dependence"), c("independent", "clustered"))
K_grid_controls <- integer_arg(arg("K"), seq(0L, 240L, by = 20L))

scenarios <- expand.grid(
  error_dependence = error_dependences,
  regressor_configuration = regressor_configurations,
  stringsAsFactors = FALSE
)
scenarios$model_id <- mapply(simulation_model_id, scenarios$error_dependence, scenarios$regressor_configuration)
scenarios <- scenarios[order(scenarios$model_id), ]
scenarios$scenario_id <- seq_len(nrow(scenarios))

if (!config$append) {
  if (file.exists(config$manifest_file)) unlink(config$manifest_file)
  clear_raw_chunks()
}

message("Writing raw simulation chunks to: ", config$raw_dir)
message("Writing raw manifest to: ", config$manifest_file)
message("Replications per design: ", config$S)
message("Hadamard estimators included: ", config$include_hadamard)
message("Hadamard solver: ", config$hadamard_solver,
        ", tol=", config$hadamard_tol,
        ", maxit=", config$hadamard_maxit)
message("Estimator families: ", paste(config$families, collapse = ","))
message("Regressor configurations: ", paste(regressor_configurations, collapse = ","))
message("Error dependence: ", paste(error_dependences, collapse = ","))
message("K grid: ", paste(K_grid_controls, collapse = ","))
message("Target regressor variance: 1 + control_index^", config$x_variance_power)
message("Error variance cap: c_u=", config$c_u)
message("Cluster parameters: rho=", config$rho, ", p_xi=", config$p_xi)
message("Target regressor rho_x: independent=", config$rho_x_independent,
        ", clustered=", config$rho_x_clustered)
message("Cluster size: ", config$cluster_size)
message("Parallel cores: ", config$cores)

worker_cluster <- NULL
if (config$cores > 1L) {
  worker_cluster <- parallel::makeCluster(config$cores)
  on.exit(parallel::stopCluster(worker_cluster), add = TRUE)
  parallel::clusterExport(worker_cluster, ls(envir = .GlobalEnv), envir = .GlobalEnv)
}

start_time <- Sys.time()

for (sc in seq_len(nrow(scenarios))) {
  scenario <- scenarios[sc, ]
  for (K_controls in K_grid_controls) {
    message("Scenario ", sc, "/", nrow(scenarios),
            " (model ", scenario$model_id, ", ", scenario$error_dependence,
            ", ", scenario$regressor_configuration, "), K_controls=", K_controls,
            ", time=", format(Sys.time(), "%H:%M:%S"))

    constants <- get_scale_constants(K_controls, scenario$regressor_configuration)
    rows <- run_replications(seq_len(config$S), scenario, K_controls, constants, worker_cluster)

    chunk <- do.call(rbind, rows)
    leading <- c("simulation", "scenario_id", "model_id", "n", "G", "T_max", "K_controls", "K_total",
                 "cluster_size", "error_dependence", "regressor_configuration", "covariate_type",
                 "leverage_design", "error_distribution", "regression", "family", "method")
    chunk <- chunk[, c(leading, setdiff(names(chunk), leading))]
    chunk_file <- raw_chunk_file(scenario$model_id, K_controls)
    write_raw_chunk(chunk, chunk_file)
    manifest_row <- data.frame(
      scenario_id = scenario$scenario_id,
      model_id = scenario$model_id,
      error_dependence = scenario$error_dependence,
      regressor_configuration = scenario$regressor_configuration,
      K_controls = K_controls,
      file = file.path("raw", basename(chunk_file)),
      rows = nrow(chunk),
      stringsAsFactors = FALSE
    )
    append_csv(manifest_row, config$manifest_file)
  }
}

message("Done. Elapsed time: ", round(difftime(Sys.time(), start_time, units = "mins"), 2), " minutes")
}
