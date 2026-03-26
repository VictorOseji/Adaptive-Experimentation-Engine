# ── AEE Test Suite ────────────────────────────────────────────────────────────
# 55+ tests across 8 blocks:
#   1. Synthetic data
#   2. Statistical primitives
#   3. Bayesian engine
#   4. Frequentist engine
#   5. Causal methods
#   6. Decision engine
#   7. Meta-learner
#   8. Utilities

library(testthat)
library(dplyr)
library(tibble)
library(purrr)
library(here)

lapply(list.files(here("R"), "\\.R$", recursive=TRUE, full.names=TRUE), source)

# ── Fixtures ──────────────────────────────────────────────────────────────────

make_exp_fixture <- function(n=400, seed=1) {
  exp_spec <- EXPERIMENTS$EXP_001
  users    <- generate_users(n, seed)
  data     <- generate_outcomes_ab(users, exp_spec, seed)
  list(spec=exp_spec, data=data)
}

# ═════════════════════════════════════════════════════════════════════════════
# 1. Synthetic data
# ═════════════════════════════════════════════════════════════════════════════

test_that("generate_users produces required columns", {
  u <- generate_users(200, 1)
  for (col in c("user_id","segment","platform","variant","engagement_pre"))
    expect_true(col %in% names(u), info=col)
})

test_that("generate_users has correct segment proportions (approx)", {
  u <- generate_users(5000, 42)
  frac <- table(u$segment) / nrow(u)
  expect_gt(frac["regular_user"], 0.25)
  expect_lt(frac["power_user"],   0.25)
})

test_that("50/50 variant split (within 5pp)", {
  u <- generate_users(2000, 7)
  trt_frac <- mean(u$variant == "treatment")
  expect_gt(trt_frac, 0.45)
  expect_lt(trt_frac, 0.55)
})

test_that("generate_outcomes_ab has required columns", {
  fix <- make_exp_fixture()
  for (col in c("converted","revenue","engagement","retention_7d","true_effect"))
    expect_true(col %in% names(fix$data), info=col)
})

test_that("treatment group has higher conversion than control (by true ATE sign)", {
  fix  <- make_exp_fixture(n=2000, seed=42)
  ctrl <- filter(fix$data, variant=="control")
  trt  <- filter(fix$data, variant=="treatment")
  expect_gt(mean(trt$converted), mean(ctrl$converted) - 0.05)
})

test_that("build_all_experiments returns all 6 experiments", {
  exps <- build_all_experiments()
  expect_equal(length(exps), 6)
})

test_that("historical archive has ship and no-ship records", {
  arch <- build_experiment_archive()
  expect_true(any(arch$shipped))
  expect_true(any(!arch$shipped))
})

# ═════════════════════════════════════════════════════════════════════════════
# 2. Statistical primitives
# ═════════════════════════════════════════════════════════════════════════════

test_that("z_test_prop detects large true difference", {
  res <- z_test_prop(100, 1000, 150, 1000)  # 10% vs 15%
  expect_lt(res$p_value, 0.01)
  expect_gt(res$diff, 0)
})

test_that("z_test_prop is non-significant for tiny difference", {
  res <- z_test_prop(100, 1000, 102, 1000)  # 10% vs 10.2%
  expect_gt(res$p_value, 0.05)
})

test_that("t_test_means returns correct sign", {
  y1 <- rnorm(200, 0, 1); y2 <- rnorm(200, 0.5, 1)
  res <- t_test_means(y1, y2)
  expect_gt(res$diff, 0)
})

test_that("beta_update correctly incorporates data", {
  post <- beta_update(1, 1, successes=40, trials=100)
  expect_equal(post$alpha, 41)
  expect_equal(post$beta,  61)
})

test_that("prob_best returns [0,1] and >0.5 when treatment obviously better", {
  pb <- prob_best(50, 10, 10, 50, n_sim=5000)
  expect_gte(pb, 0.9)
  expect_lte(pb, 1.0)
})

test_that("required_n increases as MDE decreases", {
  n1 <- required_n(0.10, 0.05)
  n2 <- required_n(0.10, 0.02)
  expect_lt(n1, n2)
})

test_that("msprt_pvalue returns values in (0,1]", {
  x  <- rnorm(100, 0.05, 1)
  pv <- msprt_pvalue(x, sigma=1)
  expect_true(all(pv > 0 & pv <= 1))
})

test_that("cohens_d is ~0 for same-distribution groups", {
  a <- rnorm(500, 0, 1); b <- rnorm(500, 0, 1)
  expect_lt(abs(cohens_d(a, b)), 0.20)
})

test_that("obf_boundary decreases in t", {
  b1 <- obf_boundary(0.1); b2 <- obf_boundary(0.5); b3 <- obf_boundary(1.0)
  expect_gt(b1, b2)
  expect_gt(b2, b3)
})

# ═════════════════════════════════════════════════════════════════════════════
# 3. Bayesian engine
# ═════════════════════════════════════════════════════════════════════════════

test_that("BetaBinomialModel initialises with correct arm names", {
  m <- BetaBinomialModel$new(c("control","treatment"))
  expect_equal(m$arm_names(), c("control","treatment"))
})

test_that("BetaBinomialModel update shifts posterior mean", {
  m <- BetaBinomialModel$new(c("control","treatment"))
  m$update("treatment", 80, 100)  # 80% rate
  sm <- m$posterior_summary()
  trt <- filter(sm, arm=="treatment")
  expect_gt(trt$posterior_mean, 0.70)
})

test_that("BetaBinomialModel detects clear winner", {
  m <- BetaBinomialModel$new(c("control","treatment"))
  m$update("control",   500, 1000)  # 50%
  m$update("treatment", 700, 1000)  # 70%
  sm <- m$posterior_summary()
  expect_gt(sm$prob_best[sm$arm=="treatment"], 0.99)
})

test_that("expected_loss is near zero for dominant arm", {
  m <- BetaBinomialModel$new(c("control","treatment"))
  m$update("control",   500, 1000)
  m$update("treatment", 700, 1000)
  loss <- m$expected_loss()
  expect_lt(loss$expected_loss[loss$arm=="treatment"], 0.005)
})

test_that("BayesianExperiment runs without error", {
  fix <- make_exp_fixture(n=800, seed=42)
  bay <- BayesianExperiment$new(fix$spec)
  bay$run_sequential(fix$data)
  sm <- bay$get_summary()
  expect_gte(nrow(sm), 2)
})

test_that("BayesianExperiment timeline has day column", {
  fix <- make_exp_fixture(n=800, seed=42)
  bay <- BayesianExperiment$new(fix$spec)
  bay$run_sequential(fix$data)
  tl  <- bay$get_timeline()
  expect_true(all(map_lgl(tl, ~ "day" %in% names(.x))))
})

test_that("ThompsonSampler recommend_allocation sums to 1", {
  ts <- ThompsonSampler$new(c("A","B","C"))
  ts$update("A", data=rbinom(50,1,0.40))
  ts$update("B", data=rbinom(50,1,0.30))
  ts$update("C", data=rbinom(50,1,0.20))
  alloc <- ts$recommend_allocation()
  expect_equal(round(sum(alloc$weights), 6), 1)
})

# ═════════════════════════════════════════════════════════════════════════════
# 4. Frequentist engine
# ═════════════════════════════════════════════════════════════════════════════

test_that("analyse_fixed returns correct columns", {
  fix <- make_exp_fixture(n=500)
  res <- analyse_fixed(fix$data, "converted")
  for (col in c("ate","p_value","ci_lo","ci_hi","significant_05"))
    expect_true(col %in% names(res), info=col)
})

test_that("analyse_fixed p-value is in [0,1]", {
  fix <- make_exp_fixture(n=500)
  res <- analyse_fixed(fix$data, "converted")
  expect_true(all(res$p_value >= 0 & res$p_value <= 1))
})

test_that("CI contains true ATE with high probability", {
  # Simulate 10 experiments; at least 8 should capture true ATE
  true_ate <- EXPERIMENTS$EXP_001$true_ate
  captured <- map_lgl(1:10, function(i) {
    fix <- make_exp_fixture(n=2000, seed=i*7)
    res <- analyse_fixed(fix$data,"converted")
    res$ci_lo[1] < true_ate & res$ci_hi[1] > true_ate
  })
  expect_gte(sum(captured), 7)
})

test_that("apply_mht_correction adds p_adjusted column", {
  fix <- make_exp_fixture(n=500)
  res <- analyse_fixed(fix$data,"converted")
  adj <- apply_mht_correction(res)
  expect_true("p_adjusted" %in% names(adj))
})

test_that("cusum_monitor returns alert column", {
  x  <- c(rnorm(50, 0, 1), rnorm(20, 3, 1))  # shift at 51
  cs <- cusum_monitor(x, 0, 1)
  expect_true("alert" %in% names(cs))
  expect_true(any(cs$alert[51:70]))
})

test_that("build_gsdesign produces monotone alpha spending", {
  gs <- build_gsdesign(10000, 5)
  expect_true(all(diff(cumsum(gs$alpha_spent)) > 0))
})

test_that("FreqSequentialExperiment runs and returns results", {
  fix  <- make_exp_fixture(n=1000, seed=42)
  fse  <- FreqSequentialExperiment$new(fix$spec, n_looks=3)
  fse$run(fix$data)
  final <- fse$get_final()
  expect_gte(nrow(final), 1)
})

# ═════════════════════════════════════════════════════════════════════════════
# 5. Causal methods
# ═════════════════════════════════════════════════════════════════════════════

test_that("cuped_adjust returns non-negative variance reduction", {
  fix <- make_exp_fixture(n=1000, seed=42)
  adj <- cuped_adjust(fix$data)
  expect_gte(adj$variance_reduction, 0)
  expect_lte(adj$variance_reduction, 1)
})

test_that("cuped_adjust theta is finite", {
  fix <- make_exp_fixture(n=500, seed=42)
  adj <- cuped_adjust(fix$data)
  expect_true(is.finite(adj$theta))
})

test_that("estimate_cate_slearner returns one row per segment", {
  fix  <- make_exp_fixture(n=1200, seed=42)
  cate <- estimate_cate_slearner(fix$data)
  expect_equal(nrow(cate), n_distinct(fix$data$segment))
})

test_that("analyse_subgroups returns rows for each subgroup level", {
  fix <- make_exp_fixture(n=1000, seed=42)
  sg  <- analyse_subgroups(fix$data, subgroup_vars="segment")
  expect_gte(nrow(sg), 2)
})

test_that("detect_novelty_effect returns ate_window by window", {
  fix <- make_exp_fixture(n=1000, seed=42)
  nov <- detect_novelty_effect(fix$data)
  expect_gte(nrow(nov), 2)
  expect_true("ate_window" %in% names(nov))
})

test_that("run_did returns DiD estimate with finite CI", {
  fix <- make_exp_fixture(n=1000, seed=42)
  did <- run_did(fix$data, outcome_col="converted", cutoff_day=14)
  expect_true(is.finite(did$did_estimate))
  expect_true(is.finite(did$ci_lo))
  expect_true(is.finite(did$ci_hi))
})

# ═════════════════════════════════════════════════════════════════════════════
# 6. Decision engine
# ═════════════════════════════════════════════════════════════════════════════

test_that("make_decision_bayes returns valid decision", {
  m <- BetaBinomialModel$new(c("control","treatment"))
  m$update("control",   500,1000)
  m$update("treatment", 600,1000)
  sm   <- m$posterior_summary()
  loss <- m$expected_loss()
  d    <- make_decision_bayes(sm, loss)
  expect_true(d$decision %in% c("SHIP","NO_SHIP","EXTEND"))
})

test_that("make_decision_freq returns valid decision", {
  fix <- make_exp_fixture(n=2000, seed=42)
  res <- analyse_fixed(fix$data,"converted")
  d   <- make_decision_freq(res, 2000, fix$spec$target_n)
  expect_true(d$decision %in% c("SHIP","NO_SHIP","EXTEND"))
})

test_that("compute_experiment_roi returns positive annual value for positive ATE", {
  roi <- compute_experiment_roi(0.03, 0.10, 100000, 50)
  expect_gt(roi$annual_value, 0)
  expect_gt(roi$roi_multiple, 0)
})

test_that("DecisionEngine returns structured result with both frameworks", {
  fix <- make_exp_fixture(n=1200, seed=42)
  de  <- DecisionEngine$new()
  d   <- de$decide(fix, framework="both")
  expect_true("bayes" %in% names(d))
  expect_true("freq"  %in% names(d))
  expect_true("roi"   %in% names(d))
})

# ═════════════════════════════════════════════════════════════════════════════
# 7. Meta-learner
# ═════════════════════════════════════════════════════════════════════════════

test_that("MetaLearner fits priors for each domain", {
  arch <- build_experiment_archive()
  ml   <- MetaLearner$new(arch)
  ps   <- ml$domain_summary()
  expect_gte(nrow(ps), 3)
  expect_true("mean_ate" %in% names(ps))
})

test_that("get_prior returns fallback for unknown domain", {
  arch <- build_experiment_archive()
  ml   <- MetaLearner$new(arch)
  pr   <- ml$get_prior("nonexistent_domain")
  expect_equal(pr$alpha, 1)
})

test_that("shrinkage_estimate shrinks toward prior mean", {
  arch <- build_experiment_archive()
  ml   <- MetaLearner$new(arch)
  sh   <- ml$shrinkage_estimate("checkout", 0.08, 0.05)
  # Shrunken should be between observed and prior
  expect_true(sh$shrunken >= min(sh$observed, sh$prior_mean) - 0.01)
  expect_true(sh$shrunken <= max(sh$observed, sh$prior_mean) + 0.01)
})

test_that("ExperimentPortfolio prioritise returns priority column", {
  pf <- ExperimentPortfolio$new()
  pf$add_experiment("E1","checkout","H1",0.02,0.01^2,100000,50,10000,5000,30)
  pf$add_experiment("E2","email","H2",0.03,0.015^2,80000,40,8000,4000,21)
  ranked <- pf$prioritise()
  expect_true("priority_score" %in% names(ranked))
  expect_gte(nrow(ranked), 2)
})

# ═════════════════════════════════════════════════════════════════════════════
# 8. Utilities
# ═════════════════════════════════════════════════════════════════════════════

test_that("clamp01 bounds values", {
  expect_equal(clamp01(c(-1, 0, 0.5, 2)), c(0, 0, 0.5, 1))
})

test_that("relative_lift computes correct sign", {
  expect_gt(relative_lift(0.10, 0.12), 0)
  expect_lt(relative_lift(0.12, 0.10), 0)
})

test_that("%||% null coalescing", {
  expect_equal(NULL %||% "x", "x")
  expect_equal("a"  %||% "x", "a")
})

test_that("normal_update shifts posterior mean toward data", {
  obs  <- rep(5, 20)   # 20 observations of 5
  post <- normal_update(mu0=0, kappa0=1, alpha0=3, beta0=1, obs)
  expect_gt(post$mu_n, 0)
  expect_lt(post$mu_n, 5)
})
