# ── AEE: Utilities ────────────────────────────────────────────────────────────

library(cli)
library(glue)
library(dplyr)
library(tibble)
library(purrr)
library(stringr)

# ── Logging ───────────────────────────────────────────────────────────────────

aee_log <- function(level = c("INFO","WARN","ERROR","DEBUG"), msg, agent = "AEE") {
  level <- match.arg(level)
  ts    <- format(Sys.time(), "%H:%M:%S")
  col   <- switch(level,
    INFO  = cli::col_green,  WARN  = cli::col_yellow,
    ERROR = cli::col_red,    DEBUG = cli::col_cyan)
  cli::cat_line(glue("[{ts}] [{col(level)}] [{agent}] {msg}"))
}

`%||%` <- function(a, b) if (!is.null(a) && length(a) > 0 && !is.na(a[1])) a else b

sep <- function(ch = "─", n = 64) strrep(ch, n)

# ── Core statistical primitives ───────────────────────────────────────────────

# Pooled standard error for two proportions
se_prop_diff <- function(p1, n1, p2, n2) {
  sqrt(p1*(1-p1)/n1 + p2*(1-p2)/n2)
}

# Pooled SE for two means
se_mean_diff <- function(s1, n1, s2, n2) {
  sqrt(s1^2/n1 + s2^2/n2)
}

# Frequentist z-test for proportions
z_test_prop <- function(x_ctrl, n_ctrl, x_trt, n_trt) {
  p_ctrl <- x_ctrl / n_ctrl
  p_trt  <- x_trt  / n_trt
  p_pool <- (x_ctrl + x_trt) / (n_ctrl + n_trt)
  se     <- sqrt(p_pool * (1-p_pool) * (1/n_ctrl + 1/n_trt))
  z      <- (p_trt - p_ctrl) / (se + 1e-10)
  pval   <- 2 * pnorm(-abs(z))
  list(diff=p_trt - p_ctrl, z=z, p_value=pval,
       ci_lo = (p_trt-p_ctrl) - 1.96*se_prop_diff(p_trt,n_trt,p_ctrl,n_ctrl),
       ci_hi = (p_trt-p_ctrl) + 1.96*se_prop_diff(p_trt,n_trt,p_ctrl,n_ctrl))
}

# Two-sample t-test wrapper
t_test_means <- function(y_ctrl, y_trt) {
  r <- t.test(y_trt, y_ctrl, var.equal = FALSE)
  list(diff    = unname(diff(r$estimate)),
       t_stat  = unname(r$statistic),
       p_value = r$p.value,
       ci_lo   = r$conf.int[1],
       ci_hi   = r$conf.int[2],
       df      = unname(r$parameter))
}

# ── Bayesian Beta-Binomial update ─────────────────────────────────────────────

beta_update <- function(alpha0 = 1, beta0 = 1, successes, trials) {
  list(
    alpha = alpha0 + successes,
    beta  = beta0  + (trials - successes)
  )
}

beta_mean  <- function(alpha, beta) alpha / (alpha + beta)
beta_var   <- function(alpha, beta) (alpha * beta) / ((alpha+beta)^2 * (alpha+beta+1))
beta_ci    <- function(alpha, beta, p=0.05) qbeta(c(p/2, 1-p/2), alpha, beta)

# P(treatment > control) via Monte Carlo
prob_best <- function(alpha_trt, beta_trt, alpha_ctrl, beta_ctrl, n_sim=50000) {
  t_samples <- rbeta(n_sim, alpha_trt,  beta_trt)
  c_samples <- rbeta(n_sim, alpha_ctrl, beta_ctrl)
  mean(t_samples > c_samples)
}

# Expected loss (Bayesian regret)
expected_loss <- function(alpha_trt, beta_trt, alpha_ctrl, beta_ctrl, n_sim=50000) {
  t_s <- rbeta(n_sim, alpha_trt,  beta_trt)
  c_s <- rbeta(n_sim, alpha_ctrl, beta_ctrl)
  # Loss from choosing treatment when control is better
  loss_choose_trt  <- mean(pmax(0, c_s - t_s))
  loss_choose_ctrl <- mean(pmax(0, t_s - c_s))
  list(loss_trt=loss_choose_trt, loss_ctrl=loss_choose_ctrl)
}

# ── Normal-Normal conjugate update (for continuous metrics) ───────────────────

normal_update <- function(mu0=0, kappa0=1, alpha0=1, beta0=1, obs) {
  n    <- length(obs)
  xbar <- mean(obs)
  s2   <- var(obs)
  kn   <- kappa0 + n
  mun  <- (kappa0*mu0 + n*xbar) / kn
  an   <- alpha0 + n/2
  bn   <- beta0 + 0.5*sum((obs-xbar)^2) + (kappa0*n*(xbar-mu0)^2)/(2*kn)
  list(mu_n=mun, kappa_n=kn, alpha_n=an, beta_n=bn,
       post_mean=mun, post_sd=sqrt(bn/(an-1)/kn))
}

# ── Sequential stopping rules ─────────────────────────────────────────────────

# O'Brien-Fleming alpha spending (group sequential)
obf_boundary <- function(t, alpha=0.05) {
  # t ∈ [0,1]: fraction of max sample size used
  2 * (1 - pnorm(qnorm(1-alpha/2) / sqrt(t + 1e-9)))
}

# SPRT (Sequential Probability Ratio Test) for normal means
sprt_test <- function(y, mu0=0, mu1=0.1, sigma=1, alpha=0.05, beta=0.20) {
  n        <- length(y)
  log_lr   <- cumsum((mu1-mu0)/sigma^2 * (y - (mu0+mu1)/2))
  A        <- log(1 - beta) - log(alpha)
  B        <- log(beta) - log(1 - alpha)
  decision <- case_when(
    log_lr >= A ~ "reject_H0",
    log_lr <= B ~ "accept_H0",
    TRUE        ~ "continue"
  )
  tibble(n=seq_len(n), log_lr=log_lr, decision=decision,
         boundary_A=A, boundary_B=B)
}

# Always-valid p-value (mixture sequential test, mSPRT)
msprt_pvalue <- function(y, sigma, rho=0.5) {
  # E-process martingale — provides anytime-valid inference
  n     <- seq_along(y)
  xbar  <- cumsum(y) / n
  V     <- sigma^2
  # Mixture likelihood ratio
  lr    <- sqrt(n*rho^2 / (n*rho^2 + V)) *
           exp(n^2 * rho^2 * xbar^2 / (2 * V * (n*rho^2 + V)))
  pmin(1, 1/lr)
}

# ── Power and sample size ─────────────────────────────────────────────────────

required_n <- function(baseline_rate, mde, alpha=0.05, power=0.80,
                       two_sided=TRUE) {
  p1 <- baseline_rate
  p2 <- baseline_rate + mde
  za <- qnorm(1 - alpha / (1 + two_sided))
  zb <- qnorm(power)
  n  <- (za * sqrt(2*p1*(1-p1)) + zb * sqrt(p1*(1-p1) + p2*(1-p2)))^2 /
        (p1 - p2)^2
  ceiling(n)
}

# ── Multi-armed bandit allocation ─────────────────────────────────────────────

thompson_allocation <- function(alphas, betas, n_sim=5000) {
  k       <- length(alphas)
  samples <- matrix(rbeta(n_sim * k, rep(alphas, each=n_sim),
                           rep(betas,  each=n_sim)), n_sim, k)
  best    <- max.col(samples)
  table(best) / n_sim
}

# UCB1 allocation weight
ucb1_score <- function(mu_hat, n_arm, n_total, c=2) {
  mu_hat + sqrt(c * log(n_total) / (n_arm + 1e-6))
}

# ── Effect size helpers ───────────────────────────────────────────────────────

cohens_d <- function(y1, y2) {
  sp <- sqrt(((length(y1)-1)*var(y1) + (length(y2)-1)*var(y2)) /
             (length(y1) + length(y2) - 2))
  (mean(y1) - mean(y2)) / sp
}

relative_lift <- function(x_ctrl, x_trt) (x_trt - x_ctrl) / (x_ctrl + 1e-9) * 100

clamp01 <- function(x) pmax(0, pmin(1, x))
