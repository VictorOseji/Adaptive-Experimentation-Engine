# ── AEE: Causal Inference Module ─────────────────────────────────────────────
# Implements four causal identification strategies beyond naive A/B:
#   1. CUPED  — Controlled Experiment using Pre-Experiment Data
#               (covariate adjustment for variance reduction)
#   2. Diff-in-diff  — for panel / quasi-experimental settings
#   3. Synthetic Control  — for aggregate-level comparisons
#   4. Instrumental Variable  — for non-compliance / intent-to-treat

library(R6)
library(tibble)
library(dplyr)
library(purrr)
library(tidyr)
library(glue)

# ── 1. CUPED (Controlled Experiment using Pre-Experiment Data) ────────────────
# Reduces variance and improves power by adjusting for pre-experiment
# covariate correlated with the outcome.
#
# Y_cuped = Y - theta * (X - E[X])
# theta   = Cov(Y, X) / Var(X)
# Variance reduction: 1 - Corr(Y,X)^2

cuped_adjust <- function(data_df,
                          outcome_col   = "converted",
                          covariate_col = "engagement_pre",
                          treatment_col = "variant",
                          control_name  = "control") {
  # Compute theta on control arm only (prevents leakage)
  ctrl  <- filter(data_df, .data[[treatment_col]] == control_name)
  theta <- cov(ctrl[[outcome_col]], ctrl[[covariate_col]]) /
           var(ctrl[[covariate_col]])

  xbar  <- mean(data_df[[covariate_col]], na.rm=TRUE)

  data_out <- data_df |>
    mutate(
      y_cuped  = .data[[outcome_col]] - theta * (.data[[covariate_col]] - xbar),
      theta    = theta,
      x_bar    = xbar
    )

  # Variance reduction
  var_orig  <- var(data_df[[outcome_col]])
  var_cuped <- var(data_out$y_cuped)
  vr        <- 1 - var_cuped / var_orig

  aee_log("INFO",
          glue("CUPED: theta={round(theta,4)}, variance reduction={round(vr*100,1)}%"),
          "CUPED")
  list(data=data_out, theta=theta, variance_reduction=vr)
}

# Run CUPED-adjusted analysis
analyse_cuped <- function(data_df, outcome_col="converted",
                           covariate_col="engagement_pre") {
  adj <- cuped_adjust(data_df, outcome_col, covariate_col)

  raw_result   <- analyse_fixed(data_df, outcome_col)
  cuped_result <- analyse_fixed(adj$data, "y_cuped")

  list(
    raw             = raw_result,
    cuped           = cuped_result,
    theta           = adj$theta,
    variance_reduction = adj$variance_reduction,
    power_improvement  = 1 / (1 - adj$variance_reduction) - 1
  )
}

# ── 2. Diff-in-Diff ────────────────────────────────────────────────────────────
# Estimates ATE using panel structure: compares change over time in
# treatment group vs change in control group.
#
# DiD estimator = (Y_trt_post - Y_trt_pre) - (Y_ctrl_post - Y_ctrl_pre)

run_did <- function(panel_df,
                     unit_col    = "user_id",
                     time_col    = "arrival_day",
                     outcome_col = "converted",
                     treat_col   = "variant",
                     cutoff_day  = 14) {

  data <- panel_df |>
    mutate(
      post      = .data[[time_col]] >= cutoff_day,
      treated   = .data[[treat_col]] == "treatment"
    )

  # Two-way DiD via OLS: Y ~ treated + post + treated*post
  fmla <- as.formula(glue("{outcome_col} ~ treated + post + treated:post"))
  fit  <- lm(fmla, data=data)
  coef_tbl <- as.data.frame(summary(fit)$coefficients) |>
    tibble::rownames_to_column("term") |>
    tibble::as_tibble() |>
    setNames(c("term","estimate","std_error","t_value","p_value"))

  did_est <- coef_tbl$estimate[coef_tbl$term == "treated:postTRUE"]
  did_se  <- coef_tbl$std_error[coef_tbl$term == "treated:postTRUE"]
  did_p   <- coef_tbl$p_value[coef_tbl$term   == "treated:postTRUE"]

  # Pre-period means (parallel trends check)
  pre <- filter(data, !post)
  pt_check <- pre |>
    group_by(treated) |>
    summarise(mean_pre=mean(.data[[outcome_col]], na.rm=TRUE), .groups="drop") |>
    summarise(diff_pre=diff(mean_pre)) |>
    pull(diff_pre)

  aee_log("INFO",
          glue("DiD estimate: {round(did_est,4)} (p={round(did_p,4)}), ",
               "pre-period diff={round(pt_check,4)}"),
          "DID")

  list(
    did_estimate    = did_est,
    did_se          = did_se,
    did_p_value     = did_p,
    ci_lo           = did_est - 1.96*did_se,
    ci_hi           = did_est + 1.96*did_se,
    parallel_trends_diff = pt_check,
    coef_table      = coef_tbl,
    model_fit       = fit
  )
}

# ── 3. Synthetic Control ───────────────────────────────────────────────────────
# For aggregate-level comparisons (e.g., markets, cities, products)
# where one unit is treated; construct a weighted control from donors.

synthetic_control <- function(outcome_matrix,  # nrow=units, ncol=time_periods
                               treated_unit,    # index of treated unit
                               pre_period,      # column indices for pre-period
                               post_period) {   # column indices for post-period

  donor_units <- setdiff(seq_len(nrow(outcome_matrix)), treated_unit)
  Y_pre_trt   <- outcome_matrix[treated_unit, pre_period]
  Y_pre_donor <- outcome_matrix[donor_units,  pre_period]

  # Solve for weights: minimise || Y_pre_trt - W' * Y_pre_donor ||^2
  # subject to W >= 0, sum(W) = 1
  n_donors <- nrow(Y_pre_donor)
  weights  <- rep(1/n_donors, n_donors)  # warm start (equal weights)

  # Simple projected gradient descent
  for (iter in seq_len(500)) {
    grad    <- -2 * (Y_pre_donor %*% (Y_pre_trt - t(Y_pre_donor) %*% weights))
    weights <- weights - 0.01 * as.vector(grad)
    weights <- pmax(0, weights)
    if (sum(weights) > 0) weights <- weights / sum(weights)
  }

  # Synthetic control outcome
  Y_synth <- as.vector(t(Y_pre_donor) %*% weights)  # pre
  Y_synth_post <- as.vector(
    t(outcome_matrix[donor_units, post_period]) %*% weights
  )

  Y_trt_pre  <- outcome_matrix[treated_unit, pre_period]
  Y_trt_post <- outcome_matrix[treated_unit, post_period]

  att <- mean(Y_trt_post - Y_synth_post)
  pre_fit <- cor(Y_trt_pre, Y_synth)^2

  aee_log("INFO",
          glue("Synthetic Control ATT: {round(att,4)}, pre R²={round(pre_fit,4)}"),
          "SYNTH_CTRL")

  list(
    weights      = weights,
    att          = att,
    pre_fit_r2   = pre_fit,
    y_trt_pre    = Y_trt_pre,
    y_trt_post   = Y_trt_post,
    y_synth_pre  = Y_synth,
    y_synth_post = Y_synth_post
  )
}

# ── 4. Intent-to-Treat + Complier Average Causal Effect (IV / 2SLS) ──────────
# When assignment ≠ treatment received (non-compliance),
# IV recovers the CACE for compliers.
#
# First stage:  Treatment_received ~ Randomisation + covariates
# Second stage: Outcome ~ Treatment_received_hat + covariates

run_iv_2sls <- function(data_df,
                          outcome_col   = "converted",
                          assigned_col  = "variant",       # Z (instrument)
                          received_col  = "treatment_received",  # D
                          covariates    = NULL) {

  if (!received_col %in% names(data_df)) {
    aee_log("WARN", "received_col not in data; using assigned as proxy.", "IV")
    data_df[[received_col]] <- as.integer(data_df[[assigned_col]] == "treatment")
  }

  data_df <- data_df |>
    mutate(Z = as.integer(.data[[assigned_col]] == "treatment"),
           D = .data[[received_col]])

  covar_str <- if (!is.null(covariates))
    paste("+", paste(covariates, collapse="+")) else ""

  # First stage
  fs_fmla <- as.formula(glue("D ~ Z {covar_str}"))
  fs_fit  <- lm(fs_fmla, data=data_df)
  data_df$D_hat <- fitted(fs_fit)
  f_stat  <- summary(fs_fit)$fstatistic[1]

  # Second stage
  ss_fmla <- as.formula(glue("{outcome_col} ~ D_hat {covar_str}"))
  ss_fit  <- lm(ss_fmla, data=data_df)
  cace    <- coef(ss_fit)["D_hat"]
  se_cace <- summary(ss_fit)$coefficients["D_hat","Std. Error"]

  # ITT (naive OLS on assignment)
  itt_fmla <- as.formula(glue("{outcome_col} ~ Z {covar_str}"))
  itt_fit  <- lm(itt_fmla, data=data_df)
  itt      <- coef(itt_fit)["Z"]

  # Compliance rate
  comp_rate <- mean(data_df$D[data_df$Z==1], na.rm=TRUE) -
               mean(data_df$D[data_df$Z==0], na.rm=TRUE)

  aee_log("INFO",
          glue("IV/2SLS: CACE={round(cace,4)}, ITT={round(itt,4)}, ",
               "compliance={round(comp_rate,3)}, F-stat={round(f_stat,1)}"),
          "IV")

  list(
    cace         = unname(cace),
    cace_se      = se_cace,
    ci_lo        = unname(cace) - 1.96*se_cace,
    ci_hi        = unname(cace) + 1.96*se_cace,
    itt          = unname(itt),
    compliance   = comp_rate,
    f_stat_fs    = f_stat,
    weak_iv_flag = f_stat < 10
  )
}

# ── 5. CATE estimation via S-learner and X-learner ───────────────────────────

estimate_cate_slearner <- function(data_df,
                                    outcome_col = "converted",
                                    treat_col   = "variant",
                                    feature_cols= c("segment","platform",
                                                     "tenure_days","engagement_pre")) {
  data_df <- data_df |>
    mutate(
      is_treated = as.integer(.data[[treat_col]] == "treatment"),
      across(where(is.character), as.factor)
    )

  feats <- paste(c(feature_cols, "is_treated"), collapse=" + ")
  fmla  <- as.formula(glue("{outcome_col} ~ {feats}"))
  fit   <- lm(fmla, data=data_df)

  # Predict under T=1 and T=0 for each unit
  d1 <- data_df |> mutate(is_treated=1L)
  d0 <- data_df |> mutate(is_treated=0L)

  data_df |>
    mutate(
      y_hat_trt  = predict(fit, newdata=d1),
      y_hat_ctrl = predict(fit, newdata=d0),
      cate       = y_hat_trt - y_hat_ctrl
    ) |>
    group_by(segment) |>
    summarise(
      mean_cate = mean(cate, na.rm=TRUE),
      sd_cate   = sd(cate, na.rm=TRUE),
      n         = n(),
      .groups   = "drop"
    )
}

# ── 6. Novelty effect detection (time-since-exposure analysis) ────────────────

detect_novelty_effect <- function(data_df,
                                   outcome_col = "converted",
                                   day_col     = "arrival_day",
                                   treat_col   = "variant",
                                   n_windows   = 4) {
  days   <- sort(unique(data_df[[day_col]]))
  breaks <- quantile(days, seq(0, 1, 1/n_windows))
  trt    <- filter(data_df, .data[[treat_col]] == "treatment")

  windows <- cut(trt[[day_col]], breaks, include.lowest=TRUE)
  trt     <- trt |> mutate(window=windows)
  ctrl    <- filter(data_df, .data[[treat_col]] == "control")

  map_dfr(levels(windows), function(w) {
    t_w <- filter(trt, window == w)
    c_w <- ctrl  # control is constant reference
    if (nrow(t_w) < 10) return(NULL)
    tibble(
      window        = w,
      n_trt         = nrow(t_w),
      mean_trt      = mean(t_w[[outcome_col]], na.rm=TRUE),
      mean_ctrl     = mean(c_w[[outcome_col]], na.rm=TRUE),
      ate_window    = mean(t_w[[outcome_col]], na.rm=TRUE) -
                      mean(c_w[[outcome_col]], na.rm=TRUE)
    )
  }) |>
    mutate(
      ate_first_window = ate_window[1],
      novelty_ratio    = ate_window / ate_first_window
    )
}

# ── CausalAnalyst R6: wraps all methods ──────────────────────────────────────

CausalAnalyst <- R6::R6Class("CausalAnalyst",
  public = list(

    name = "CausalAnalyst",

    cuped = function(data, outcome="converted", covariate="engagement_pre") {
      analyse_cuped(data, outcome, covariate)
    },

    did = function(panel_data, outcome="converted", cutoff=14) {
      run_did(panel_data, outcome_col=outcome, cutoff_day=cutoff)
    },

    iv = function(data, outcome="converted", covariates=c("segment","tenure_days")) {
      run_iv_2sls(data, outcome, covariates=covariates)
    },

    cate = function(data, outcome="converted",
                    features=c("segment","platform","tenure_days","engagement_pre")) {
      estimate_cate_slearner(data, outcome, feature_cols=features)
    },

    novelty = function(data, outcome="converted") {
      detect_novelty_effect(data, outcome)
    },

    subgroups = function(data, outcome="converted",
                          groups=c("segment","platform","country")) {
      analyse_subgroups(data, outcome, groups)
    }
  )
)
