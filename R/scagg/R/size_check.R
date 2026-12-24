# ── Data-driven choice of metacell size ──────────────────────────────────────
#
# Port of src/scagg/_size_check.py; see that file for the method notes.
# A known partial response is planted into the counts by binomial thinning,
# similarity metacells are built at each candidate size, and the size whose
# donor-level tail test recovers the planted genes best (power at 5 % FDR)
# wins, averaged over random donor splits.

.SIZE_CHECK_SIZES <- c(3L, 5L, 8L, 10L, 15L, 20L, 30L, 50L, 80L, 120L, 200L)
.SC_Q         <- 0.9          # tail percentile of the donor-level test
.SC_MIN_UNITS <- 5L           # need at least this many metacells per donor
.SC_FRAC_DE   <- 0.10
.SC_LFC       <- c(0.8, 2.0)  # natural-log fold change range of planted genes

# edgeR-style log2 CPM with prior count 1 scaled by library size (units x genes).
.sc_logcpm <- function(X) {
  lib <- pmax(rowSums(X), 1)
  prior <- lib / mean(lib)
  log2((X + prior) / (lib + 2 * prior) * 1e6)
}

.sc_trigamma_inv <- function(x) {
  y <- 0.5 + 1 / x
  for (i in seq_len(50L)) {
    tri <- trigamma(y)
    dif <- tri * (1 - tri / x) / psigamma(y, 2L)
    y <- y + dif
    if (-dif / y < 1e-8) break
  }
  y
}

# Centred running mean of y against x over a fraction of the points.
.sc_running_mean <- function(x, y, frac = 0.3) {
  n <- length(x)
  o <- order(x, method = "radix")
  w <- max(3L, as.integer(frac * n))
  cs <- c(0, cumsum(y[o]))
  lo <- pmin(pmax(seq_len(n) - 1L - w %/% 2L, 0L), n - w)
  out <- numeric(n)
  out[o] <- (cs[lo + w + 1L] - cs[lo + 1L]) / w
  out
}

# Two-group moderated t-test (limma-trend style) on a genes x samples matrix.
.sc_moderated_t <- function(y, is_b) {
  g <- as.logical(is_b)
  n1 <- sum(!g); n2 <- sum(g)
  m1 <- rowMeans(y[, !g, drop = FALSE]); m2 <- rowMeans(y[, g, drop = FALSE])
  diff <- m2 - m1
  d <- n1 + n2 - 2
  s2 <- (rowSums((y[, !g, drop = FALSE] - m1)^2) + rowSums((y[, g, drop = FALSE] - m2)^2)) / d
  ok <- s2 > 1e-8
  p <- rep(1, length(s2))
  if (sum(ok) < 10L) return(list(p = p, diff = diff))
  e <- log(s2[ok]) - digamma(d / 2) + log(d / 2)
  trend <- .sc_running_mean(rowMeans(y)[ok], e)
  evar <- mean((e - trend)^2) * sum(ok) / (sum(ok) - 1) - trigamma(d / 2)
  if (evar > 0) {
    d0 <- 2 * .sc_trigamma_inv(evar)
    s02 <- exp(trend + digamma(d0 / 2) - log(d0 / 2))
    post <- (d0 * s02 + d * s2[ok]) / (d0 + d)
    df <- d + d0
  } else {
    post <- exp(trend); df <- 1e6
  }
  t <- diff[ok] / sqrt(post * (1 / n1 + 1 / n2))
  p[ok] <- 2 * stats::pt(abs(t), df, lower.tail = FALSE)
  list(p = p, diff = diff)
}

# Donor-level tail test on unit counts X (units x genes).
.sc_tail_test <- function(X, unit_donor, donors, is_b) {
  y <- .sc_logcpm(X)
  tail_q <- function(q) vapply(donors, function(d) {
    apply(y[unit_donor == d, , drop = FALSE], 2L, stats::quantile, probs = q,
          names = FALSE, type = 7L)
  }, numeric(ncol(y)))
  th <- .sc_moderated_t(tail_q(.SC_Q), is_b)
  tl <- .sc_moderated_t(tail_q(1 - .SC_Q), is_b)
  list(p = pmin(1, 2 * pmin(th$p, tl$p)),
       diff = ifelse(th$p <= tl$p, th$diff, tl$diff))
}

.sc_power_at_fdr <- function(p, hit, n_true, target = 0.05) {
  o <- order(p, method = "radix")
  h <- hit[o]
  fdp <- cumsum(!h) / seq_along(h)
  ok <- which(fdp <= target)
  if (length(ok) == 0L) return(0)
  cumsum(h)[max(ok)] / max(n_true, 1)
}

# log-normalise -> HVG -> scale -> top PCs (cells x PCs).
.sc_pca <- function(X, n_hvg = 1000L, n_pcs = 20L) {
  lib <- pmax(rowSums(X), 1)
  x <- log1p(X / lib * 1e4)
  mu <- colMeans(x)
  v <- colMeans(sweep(x, 2L, mu)^2)
  score <- -(v / pmax(mu, 1e-8)) * (mu > 0.01)
  hvg <- order(score, method = "radix")[seq_len(min(n_hvg, ncol(x)))]
  z <- x[, hvg, drop = FALSE]
  sdz <- sqrt(colMeans(sweep(z, 2L, colMeans(z))^2))
  z <- sweep(sweep(z, 2L, colMeans(z)), 2L, pmax(sdz, 1e-8), "/")
  z <- pmin(pmax(z, -10), 10)
  ev <- eigen(crossprod(z), symmetric = TRUE)
  z %*% ev$vectors[, seq_len(min(n_pcs, ncol(z))), drop = FALSE]
}

.sc_metacell_counts <- function(X, donor, donors, emb, size) {
  rows <- list(); ud <- character(0)
  for (d in donors) {
    idx <- which(donor == d)
    n_mc <- length(idx) %/% size
    lab <- .balanced_partition(emb[idx, , drop = FALSE], n_mc)
    for (k in seq_len(n_mc)) {
      rows[[length(rows) + 1L]] <- colSums(X[idx[lab == k], , drop = FALSE])
      ud <- c(ud, d)
    }
  }
  list(X = do.call(rbind, rows), donor = ud)
}

# Power of the tail test at each size for one planted dataset (deterministic).
.sc_score_sizes <- function(X, donor, donors, is_b, sign, emb, sizes) {
  truth <- sign != 0
  n_per <- vapply(donors, function(d) sum(donor == d), numeric(1))
  do.call(rbind, lapply(sizes, function(s) {
    u <- .sc_metacell_counts(X, donor, donors, emb, s)
    tt <- .sc_tail_test(u$X, u$donor, donors, is_b)
    hit <- truth & (sign(tt$diff) == sign)
    data.frame(cell_size = as.integer(s),
               metacells_per_donor = stats::median(n_per %/% s),
               power = .sc_power_at_fdr(tt$p, hit, sum(truth)))
  }))
}

.sc_plant <- function(counts, donor, donors, response_frac) {
  is_b <- logical(length(donors))
  is_b[sample.int(length(donors))[seq_len(length(donors) %/% 2L)]] <- TRUE
  cell_b <- donor %in% donors[is_b]
  resp <- cell_b & (stats::runif(length(donor)) < response_frac)
  G <- ncol(counts)
  de <- sample.int(G, max(1L, round(.SC_FRAC_DE * G)))
  sgn <- numeric(G)
  sgn[de] <- sample(c(-1, 1), length(de), replace = TRUE)
  keep_p <- rep(1, G)
  keep_p[de] <- exp(-stats::runif(length(de), .SC_LFC[1], .SC_LFC[2]))
  X <- counts
  thin <- function(rows, cols) {
    if (!length(rows) || !length(cols)) return()
    sub <- X[rows, cols, drop = FALSE]
    X[rows, cols] <<- matrix(stats::rbinom(length(sub), sub,
                                           rep(keep_p[cols], each = length(rows))),
                             length(rows))
  }
  thin(which(resp), de[sgn[de] < 0])
  thin(which(!resp), de[sgn[de] > 0])
  list(X = X, is_b = is_b, sign = sgn)
}

# Planted-response check on one cell population.  `counts`: genes x cells
# (sparse or dense) count matrix; `donor`: donor of each cell.
.run_size_check <- function(counts, donor, response_frac = 0.3,
                            sizes = .SIZE_CHECK_SIZES, n_reps = 8L, seed = 0L,
                            min_cpm = 5) {
  if (!(response_frac > 0 && response_frac <= 1)) {
    stop(sprintf("[scagg] response_frac must be in (0, 1], got %s", response_frac))
  }
  donor <- as.character(donor)
  donors <- sort(unique(donor), method = "radix")
  n_per <- vapply(donors, function(d) sum(donor == d), numeric(1))
  if (length(donors) < 4L) {
    stop(sprintf("[scagg] the size check needs at least 4 donors, found %d",
                 length(donors)))
  }
  pb <- vapply(donors, function(d) Matrix::rowSums(counts[, donor == d, drop = FALSE]),
               numeric(nrow(counts)))
  cpm <- sweep(pb, 2L, pmax(colSums(pb), 1), "/") * 1e6
  genes <- which(rowSums(cpm >= min_cpm) >= length(donors) %/% 2L)
  if (length(genes) < 50L) stop("[scagg] too few expressed genes for the size check")
  X <- round(t(as.matrix(counts[genes, , drop = FALSE])))
  usable <- sort(as.integer(sizes[sizes >= 2 & min(n_per) %/% sizes >= .SC_MIN_UNITS]))
  if (!length(usable)) {
    stop(sprintf(paste0("[scagg] donors are too small for the size check: the ",
                        "smallest has %d cells, and every candidate size must leave ",
                        ">= %d metacells per donor"), min(n_per), .SC_MIN_UNITS))
  }
  set.seed(seed)
  do.call(rbind, lapply(seq_len(n_reps) - 1L, function(r) {
    pl <- .sc_plant(X, donor, donors, response_frac)
    res <- .sc_score_sizes(pl$X, donor, donors, pl$is_b, pl$sign, .sc_pca(pl$X), usable)
    cbind(rep = r, res)
  }))
}

# Counts (genes x cells, columns in the object's cell order) for the check.
.size_check_counts <- function(so_obj, assay, from_log, total_col, scale_factor) {
  assay_obj <- so_obj[[assay]]
  if (!from_log) {
    mats <- .assay_layers(assay_obj, assay, "counts")
  } else {
    md <- so_obj@meta.data
    tc <- if (is.null(total_col)) paste0("nCount_", assay) else total_col
    totals <- if (tc %in% colnames(md)) {
      stats::setNames(suppressWarnings(as.numeric(md[[tc]])), rownames(md))
    } else NULL
    mats <- suppressMessages(.recover_counts(.assay_layers(assay_obj, assay, "data"),
                                             totals, scale_factor))
  }
  m <- if (length(mats) == 1L) mats[[1]] else do.call(cbind, mats)
  m[, colnames(so_obj), drop = FALSE]
}


#' Estimate a good number of cells per metacell for a dataset
#'
#' Plants a known partial response into the counts (by binomial thinning, so
#' depth, sparsity and donor structure stay those of the data), builds
#' similarity metacells at each candidate size, and returns the size whose
#' donor-level tail test (90th / 10th percentile of metacell log-CPM per
#' donor, moderated t-test) finds the most planted genes at 5\% FDR,
#' averaged over \code{n_reps} random donor splits.  Same method as the
#' Python \code{scagg.estimate_cell_size()}.
#'
#' @param so_obj A Seurat object.
#' @param sample_col Metadata column with the donor / sample of each cell.
#' @param group_vars Optional metadata column(s) defining clusters (e.g.
#'   \code{"cell_type"}).  The check runs in each cluster with at least 4
#'   donors; the recommendation is the median of the per-cluster best sizes.
#' @param response_frac Assumed fraction of a cluster's treated cells that
#'   respond (default 0.3).  Lower values favour smaller metacells.
#' @param condition_col,control If given, only cells with
#'   \code{condition_col == control} are used, so real treatment effects do
#'   not count against any size.
#' @param assay Assay whose \code{counts} layer is used (default \code{"RNA"}).
#' @param from_log,total_col,scale_factor As in
#'   \code{\link{make_metacells_by_size}}: recover counts from the
#'   log-normalised \code{data} layer.
#' @param sizes Candidate cells per metacell.  Sizes that leave fewer than 5
#'   metacells in any donor are skipped.
#' @param n_reps Number of random splits and plants (default 8).
#' @param seed Random seed.
#'
#' @return A list with \code{cell_size} (recommended), \code{per_cluster}
#'   (best size, near-best range and cells per donor per cluster),
#'   \code{results} (power per repeat, cluster and size) and
#'   \code{response_frac}.
#'
#' @examples
#' \dontrun{
#' est <- estimate_cell_size(so, "sample", group_vars = "cell_type",
#'                           condition_col = "condition", control = "ctrl")
#' est$cell_size
#' }
#'
#' @export
estimate_cell_size <- function(
    so_obj,
    sample_col,
    group_vars    = NULL,
    response_frac = 0.3,
    condition_col = NULL,
    control       = NULL,
    assay         = "RNA",
    from_log      = FALSE,
    total_col     = NULL,
    scale_factor  = NULL,
    sizes         = .SIZE_CHECK_SIZES,
    n_reps        = 8L,
    seed          = 0L
) {
  md <- so_obj@meta.data
  if (!sample_col %in% colnames(md)) {
    stop(sprintf("[scagg] sample_col '%s' not found in metadata", sample_col))
  }
  keep <- rep(TRUE, nrow(md))
  if (!is.null(condition_col)) {
    if (is.null(control)) stop("[scagg] give control together with condition_col")
    keep <- as.character(md[[condition_col]]) == as.character(control)
    if (!any(keep)) stop(sprintf("[scagg] no cells with %s == '%s'", condition_col, control))
  }
  counts <- .size_check_counts(so_obj, assay, from_log, total_col, scale_factor)
  clusters <- setdiff(group_vars, sample_col)
  keys <- if (length(clusters)) {
    do.call(paste, c(lapply(clusters, function(v) as.character(md[[v]])), sep = "|"))
  } else rep("all", nrow(md))

  per <- list(); res_all <- list()
  for (k in unique(keys[keep])) {
    idx <- which(keep & keys == k)
    res <- tryCatch(
      .run_size_check(counts[, idx, drop = FALSE], as.character(md[[sample_col]])[idx],
                      response_frac = response_frac, sizes = sizes, n_reps = n_reps,
                      seed = seed),
      error = function(e) {
        message(sprintf("[scagg] size check skipped for %s: %s", k,
                        sub("^\\[scagg\\] ", "", conditionMessage(e))))
        NULL
      })
    if (is.null(res)) next
    m <- tapply(res$power, res$cell_size, mean)
    near <- as.integer(names(m)[m >= 0.9 * max(m)])
    donor <- as.character(md[[sample_col]])[idx]
    per[[length(per) + 1L]] <- data.frame(
      cluster = k, best = as.integer(names(m)[which.max(m)]),
      plateau_min = min(near), plateau_max = max(near),
      cells_per_donor = stats::median(as.vector(table(donor))))
    res_all[[length(res_all) + 1L]] <- cbind(res, cluster = k)
  }
  if (!length(per)) {
    stop("[scagg] the size check could not run on any cluster (see messages above)")
  }
  per <- do.call(rbind, per)
  results <- do.call(rbind, res_all)
  cand <- sort(unique(results$cell_size))
  # median of per-cluster bests, snapped to the nearest candidate (as Python:
  # integer part of the median, then nearest on the log scale)
  best <- as.integer(floor(stats::median(per$best)))
  best <- cand[which.min(abs(log(cand / best)))]
  message(sprintf("[scagg] size check (response_frac=%s): recommended cell_size = %d",
                  response_frac, best))
  if (nrow(per) > 1L && max(per$best) > 2 * min(per$best)) {
    message(sprintf(paste0("[scagg] best sizes differ between clusters (%d-%d); ",
                           "consider making metacells per cluster with its own size ",
                           "(see per_cluster)"), min(per$best), max(per$best)))
  }
  list(cell_size = best, per_cluster = per, results = results,
       response_frac = response_frac)
}
