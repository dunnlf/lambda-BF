### sufficiently small for null data
test_that("null data gives small Bayes factor", {
  for (seed in 2026:(2026 + 4)) {
    set.seed(seed)
    trees <- lapply(1:5, function(x) ape::rcoal(100))
    x <- setNames(rnorm(100), trees[[1]]$tip.label)
    bf <- lambdaBF(trees, x, N_samples = 100, return_trace = F, importance_sampling = T,
                   a = 3, d = 5, jeffreys_prior = T)
    expect_lt(bf$bf, 1)
  }
})

### sufficiently large for synthetic data
test_that("synthetic data gives large Bayes factor", {
  for (seed in 2026:(2026 + 4)) {
    set.seed(seed)
    tree <- ape::rcoal(100)
    x <- phytools::fastBM(tree)
    bf <- lambdaBF(tree, x, N_samples = 1000, return_trace = F, importance_sampling = T,
                   a = 3, d = 5, jeffreys_prior = T)
    expect_gt(bf$bf, 1)
  }
})

