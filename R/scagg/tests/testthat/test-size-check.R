skip_if_not_installed("Seurat")

fixture <- function(name) test_path("fixtures", paste0("size_check_", name, ".csv"))

test_that("size check matches the Python implementation exactly", {
  X      <- as.matrix(utils::read.csv(fixture("counts"), header = FALSE))
  emb    <- as.matrix(utils::read.csv(fixture("emb"), header = FALSE))
  donor  <- utils::read.csv(fixture("cells"))$donor
  dtab   <- utils::read.csv(fixture("donors"))
  sgn    <- utils::read.csv(fixture("sign"), header = FALSE)[[1]]
  want   <- utils::read.csv(fixture("expected_power"))
  donors <- sort(unique(donor), method = "radix")
  expect_identical(donors, dtab$donor)
  is_b <- dtab$is_b == 1

  got <- scagg:::.sc_score_sizes(X, donor, donors, is_b, sgn, emb, want$cell_size)
  expect_equal(got$power, want$power, tolerance = 1e-12)
  expect_equal(got$metacells_per_donor, want$metacells_per_donor)

  u  <- scagg:::.sc_metacell_counts(X, donor, donors, emb, 5L)
  tt <- scagg:::.sc_tail_test(u$X, u$donor, donors, is_b)
  expect_equal(tt$p, utils::read.csv(fixture("expected_p5"), header = FALSE)[[1]],
               tolerance = 1e-8)
})

make_donor_seurat <- function(n_donors = 6L, per = 120L, G = 300L) {
  set.seed(3)
  base <- stats::rlnorm(G, 0, 1.2); base <- base / sum(base) * 2000
  st_eff <- exp(matrix(stats::rnorm(2 * G, 0, 0.8), 2) *
                (matrix(stats::runif(2 * G), 2) < 0.1))
  cols <- lapply(seq_len(n_donors), function(d) {
    st <- sample.int(2, per, replace = TRUE)
    mu <- t(base * exp(stats::rnorm(G, 0, 0.2)) * t(st_eff[st, ]))
    matrix(stats::rpois(length(mu), stats::rgamma(length(mu), 5, 5 / mu)), per)
  })
  counts <- t(do.call(rbind, cols))
  dimnames(counts) <- list(paste0("g", seq_len(G)), paste0("c", seq_len(ncol(counts))))
  so <- Seurat::CreateSeuratObject(methods::as(counts, "CsparseMatrix"))
  so$sample <- rep(paste0("d", seq_len(n_donors)), each = per)
  so$cell_type <- "T"
  so$condition <- rep(c("ctrl", "trt"), each = n_donors * per / 2)
  emb <- matrix(stats::rnorm(ncol(so) * 5), ncol(so),
                dimnames = list(colnames(so), paste0("PC_", 1:5)))
  so[["pca"]] <- Seurat::CreateDimReducObject(embeddings = emb, key = "PC_", assay = "RNA")
  so
}

test_that("cell_size defaults to 10 and the check is off by default", {
  res <- quiet(make_metacells_by_size(make_donor_seurat(), c("cell_type", "sample"),
                                      assays = "RNA"))
  expect_identical(res$cell_size, 10L)
  expect_equal(ncol(res$obj), 6 * 12)
  expect_null(res$size_check)
})

test_that("estimate_cell_size returns a candidate size", {
  est <- quiet(estimate_cell_size(make_donor_seurat(), "sample", n_reps = 2L,
                                  sizes = c(3, 5, 10, 20)))
  expect_true(est$cell_size %in% c(3, 5, 10, 20))
  expect_setequal(unique(est$results$cell_size), c(3, 5, 10, 20))
  expect_true(all(est$results$power >= 0 & est$results$power <= 1))
  expect_equal(nrow(est$per_cluster), 1L)
})

test_that("sizes leaving fewer than 5 metacells per donor are skipped", {
  so <- make_donor_seurat()
  res <- scagg:::.run_size_check(SeuratObject::LayerData(so, layer = "counts"),
                                 so$sample, n_reps = 1L, sizes = c(5, 24, 25, 50))
  expect_setequal(unique(res$cell_size), c(5, 24))
})

test_that("optimize_size picks the size used for the metacells", {
  res <- quiet(make_metacells_by_size(
    make_donor_seurat(), c("cell_type", "sample"), assays = "RNA",
    method = "similarity", optimize_size = TRUE, response_frac = 0.5,
    size_check_args = list(n_reps = 2L, sizes = c(5, 10, 20))))
  expect_true(res$cell_size %in% c(5L, 10L, 20L))
  expect_equal(res$size_check$response_frac, 0.5)
  expect_equal(ncol(res$obj), 6 * (120 %/% res$cell_size))
  expect_identical(res$obj@misc$scagg_cell_size, res$cell_size)
})

test_that("bad arguments give clear errors", {
  so <- make_donor_seurat()
  expect_error(quiet(estimate_cell_size(so, "sample", condition_col = "condition",
                                        control = "ctrl", n_reps = 1L, sizes = 10)),
               "could not run")
  expect_error(scagg:::.run_size_check(SeuratObject::LayerData(so, layer = "counts"),
                                       so$sample, response_frac = 0), "response_frac")
  expect_error(quiet(make_metacells_by_size(so, "sample", assays = "RNA",
                                            optimize_size = TRUE,
                                            sample_col = "cell_type")),
               "must be one of group_vars")
  expect_error(quiet(make_metacells_by_size(so, "sample", assays = "RNA",
                                            optimize_size = TRUE,
                                            size_check_args = list(response_frac = 0.2))),
               "directly")
})
