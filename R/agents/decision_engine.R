# ── AEE: Decision Engine + Portfolio Manager ──────────────────────────────────
# Makes principled ship / no-ship / extend decisions using:
#   1. Decision rules    — Bayesian (expected loss) + frequentist (p-value + power)
#   2. Portfolio manager — prioritises experiments by expected value
#   3. ROI calculator    — converts ATE to business impact
#   4. Meta-learner      — learns from historical experiments to improve priors

library(R6)
library(tibble)
library(dplyr)
library(purrr)
library(glue)

# ── 1. Decision rules ─────────────────────────────────────────────────────────

DECISION_FRAMEWORK <- list(
  # Bayesian thresholds
  bayes = list(
    prob_best_ship    = 0.95,   # P(best) ≥ threshold → ship
    prob_best_extend  = 0.80,   # 0.80–0.95 → extend
    expected_loss_max = 0.005,  # Tolerable expected loss
    rope_lo           = -0.005, # Region of practical equivalence
    rope_hi           = 0.005
  ),
  # Frequentist thresholds
  freq = list(
    alpha        = 0.05,
    power_min    = 0.80,
    mde_fraction = 0.80   # effect ≥ 80% of target MDE → meaningful
  )
)

make_decision_bayes <- function(posterior_summary, expected_loss_df,
                                 mde = NULL) {
  trt_arm <- posterior_summary |>
    filter(arm != "control") |>
    arrange(desc(prob_best)) |>
    slice_head(n=1)

  ctrl_arm <- filter(posterior_summary, arm == "control")
  ate_est  <- trt_arm$posterior_mean - ctrl_arm$posterior_mean

  best_loss <- expected_loss_df |>
    filter(arm == trt_arm$arm) |>
    pull(expected_loss)

  p_best   <- trt_arm$prob_best
  thresholds <- DECISION_FRAMEWORK$bayes

  decision <- dplyr::case_when(
    p_best >= thresholds$prob_best_ship &
      best_loss <= thresholds$expected_loss_max  ~ "SHIP",
    p_best < 0.50                                ~ "NO_SHIP",
    p_best >= thresholds$prob_best_extend        ~ "EXTEND",
    ate_est < thresholds$rope_lo                 ~ "NO_SHIP",
    TRUE                                         ~ "EXTEND"
  )

  reasoning <- glue(
    "Winner: {trt_arm$arm} | ",
    "P(best)={round(p_best,3)} | ",
    "E[loss]={round(best_loss,4)} | ",
    "ATE={round(ate_est,4)} | ",
    "Decision: {decision}"
  )

  list(
    decision       = decision,
    winner_arm     = trt_arm$arm,
    p_best         = p_best,
    expected_loss  = best_loss,
    ate_estimate   = ate_est,
    ci_lo          = trt_arm$ci_lo_95,
    ci_hi          = trt_arm$ci_hi_95,
    reasoning      = reasoning,
    framework      = "bayesian"
  )
}

make_decision_freq <- function(freq_results, n_current,
                                target_n, mde = NULL) {
  best <- freq_results |>
    arrange(p_value) |>
    slice_head(n=1)

  power_achieved <- 1 - pnorm(qnorm(1-0.05/2) -
                               abs(best$ate)/se_mean_diff(
                                 sqrt(best$mean_ctrl*(1-best$mean_ctrl)),
                                 n_current/2,
                                 sqrt(best$mean_ctrl*(1-best$mean_ctrl)),
                                 n_current/2))

  decision <- dplyr::case_when(
    best$p_value < 0.05 & best$ate > 0              ~ "SHIP",
    best$p_value < 0.05 & best$ate < 0              ~ "NO_SHIP",
    n_current >= target_n & best$p_value >= 0.05    ~ "NO_SHIP",
    n_current  < target_n                           ~ "EXTEND",
    TRUE                                            ~ "NO_SHIP"
  )

  reasoning <- glue(
    "ATE={round(best$ate,4)}, p={round(best$p_value,4)}, ",
    "lift={round(best$relative_lift,1)}%, ",
    "power≈{round(power_achieved*100,0)}%, ",
    "N={n_current}/{target_n} | Decision: {decision}"
  )

  list(
    decision         = decision,
    treatment_arm    = best$treatment,
    ate              = best$ate,
    p_value          = best$p_value,
    ci_lo            = best$ci_lo,
    ci_hi            = best$ci_hi,
    relative_lift    = best$relative_lift,
    power_achieved   = power_achieved,
    reasoning        = reasoning,
    framework        = "frequentist"
  )
}

# ── 2. Business ROI calculator ────────────────────────────────────────────────

compute_experiment_roi <- function(ate_estimate,
                                    baseline_rate,
                                    monthly_users   = 100000,
                                    revenue_per_conv= 50,
                                    experiment_cost  = 15000,
                                    confidence       = 0.95) {
  # Incremental conversions per month
  delta_conv_rate <- ate_estimate
  monthly_delta   <- monthly_users * delta_conv_rate
  monthly_revenue <- monthly_delta * revenue_per_conv

  # Annual value (discounted at 10%)
  annual_value    <- monthly_revenue * 12 * 0.90

  # ROI and payback
  roi_multiple    <- annual_value / max(1, experiment_cost)
  payback_months  <- experiment_cost / max(1, monthly_revenue)

  # Upper/lower bound (using confidence interval)
  ci_width        <- qnorm(1-(1-confidence)/2) * sqrt(
    baseline_rate*(1-baseline_rate)/monthly_users)
  annual_lo       <- (delta_conv_rate - ci_width) * monthly_users *
                     revenue_per_conv * 12 * 0.90
  annual_hi       <- (delta_conv_rate + ci_width) * monthly_users *
                     revenue_per_conv * 12 * 0.90

  list(
    ate                  = ate_estimate,
    monthly_users        = monthly_users,
    monthly_incremental_conv = monthly_delta,
    monthly_revenue_delta= round(monthly_revenue, 0),
    annual_value         = round(annual_value, 0),
    annual_value_lo      = round(annual_lo, 0),
    annual_value_hi      = round(annual_hi, 0),
    experiment_cost      = experiment_cost,
    roi_multiple         = round(roi_multiple, 2),
    payback_months       = round(payback_months, 1)
  )
}

# ── 3. Experiment prioritisation (portfolio view) ─────────────────────────────

ExperimentPortfolio <- R6::R6Class("ExperimentPortfolio",
  private = list(exps_ = list()),
  public  = list(

    add_experiment = function(exp_id, domain, hypothesis,
                               expected_ate, variance_ate,
                               monthly_users, revenue_per_conv,
                               dev_cost, run_cost, n_days_required,
                               mutual_exclusion_group = NULL) {
      private$exps_[[exp_id]] <- list(
        id                    = exp_id,
        domain                = domain,
        hypothesis            = hypothesis,
        expected_ate          = expected_ate,
        variance_ate          = variance_ate,
        monthly_users         = monthly_users,
        revenue_per_conv      = revenue_per_conv,
        total_cost            = dev_cost + run_cost,
        n_days_required       = n_days_required,
        mutex_group           = mutual_exclusion_group %||% exp_id
      )
      invisible(self)
    },

    prioritise = function(total_budget = 200000, capacity_days = 90) {
      scores <- imap_dfr(private$exps_, function(e, id) {
        ev   <- e$expected_ate * e$monthly_users * e$revenue_per_conv * 12
        roi  <- ev / max(1, e$total_cost)
        risk <- sqrt(e$variance_ate) / (abs(e$expected_ate) + 1e-6)
        tibble(
          exp_id            = id,
          domain            = e$domain,
          expected_ev_annual= round(ev, 0),
          roi_multiple      = round(roi, 2),
          risk_cv           = round(risk, 3),
          total_cost        = e$total_cost,
          n_days            = e$n_days_required,
          mutex_group       = e$mutex_group,
          priority_score    = roi / (risk + 0.1)
        )
      }) |>
        arrange(desc(priority_score)) |>
        mutate(
          cumulative_cost = cumsum(total_cost),
          cumulative_days = cumsum(n_days),
          within_budget   = cumulative_cost <= total_budget,
          within_capacity = cumulative_days <= capacity_days,
          selected        = within_budget & within_capacity
        )
      scores
    },

    all_experiments = function() imap_dfr(private$exps_, function(e, id)
      as_tibble(e[c("id","domain","expected_ate","total_cost","n_days_required")]))
  )
)

# ── 4. Meta-learner: learns from historical experiments ────────────────────────
# Estimates prior ATE distribution per domain from historical results.
# Used to set informative Bayesian priors for new experiments.

MetaLearner <- R6::R6Class("MetaLearner",
  private = list(archive_ = NULL, priors_ = NULL),
  public  = list(

    initialize = function(archive_df) {
      private$archive_ <- archive_df
      private$priors_  <- self$fit_priors()
      aee_log("INFO",
              glue("MetaLearner fitted on {nrow(archive_df)} historical experiments."),
              "META")
    },

    fit_priors = function() {
      private$archive_ |>
        group_by(domain) |>
        summarise(
          n_exps      = n(),
          mean_ate    = mean(observed_ate, na.rm=TRUE),
          sd_ate      = sd(observed_ate, na.rm=TRUE),
          ship_rate   = mean(shipped, na.rm=TRUE),
          median_power= median(power_at_close, na.rm=TRUE),
          .groups     = "drop"
        ) |>
        mutate(
          prior_alpha = pmax(1, mean_ate / (sd_ate^2 / mean_ate + 1e-6)),
          prior_beta  = pmax(1, prior_alpha * (1 - mean_ate) / (mean_ate + 1e-6))
        )
    },

    get_prior = function(domain) {
      p <- filter(private$priors_, domain == !!domain)
      if (!nrow(p)) {
        aee_log("WARN", glue("No prior for domain '{domain}'; using flat prior."), "META")
        return(list(alpha=1, beta=1, mean_ate=0.025, sd_ate=0.02))
      }
      list(alpha = p$prior_alpha[1], beta = p$prior_beta[1],
           mean_ate = p$mean_ate[1], sd_ate = p$sd_ate[1])
    },

    domain_summary = function() private$priors_,
    archive        = function() private$archive_,

    # Empirical Bayes estimate of expected ATE for a new experiment
    shrinkage_estimate = function(domain, observed_ate, se_ate) {
      pr <- self$get_prior(domain)
      # James-Stein shrinkage toward domain mean
      lambda <- pr$sd_ate^2 / (pr$sd_ate^2 + se_ate^2)
      shrunken <- lambda * pr$mean_ate + (1-lambda) * observed_ate
      list(
        domain          = domain,
        observed        = observed_ate,
        prior_mean      = pr$mean_ate,
        shrunken        = shrunken,
        shrinkage_factor= lambda
      )
    }
  )
)

# ── DecisionEngine R6 ─────────────────────────────────────────────────────────

DecisionEngine <- R6::R6Class("DecisionEngine",
  private = list(meta_ = NULL, history_ = list()),
  public  = list(

    initialize = function(meta_learner = NULL) {
      private$meta_ <- meta_learner
      aee_log("INFO", "DecisionEngine initialised.", "DECISION")
    },

    decide = function(exp_result, framework = c("bayesian","frequentist","both")) {
      framework <- match.arg(framework)
      spec      <- exp_result$spec
      data      <- exp_result$data

      decisions <- list()

      if (framework %in% c("bayesian","both")) {
        bay_exp <- BayesianExperiment$new(spec)
        bay_exp$run_sequential(data)
        sm   <- bay_exp$get_summary()
        loss <- bay_exp$get_expected_loss()
        decisions$bayes <- make_decision_bayes(sm, loss, spec$mde)
        decisions$bayes$stopped_day <- bay_exp$stopped_at()
        decisions$bayes$posterior_summary <- sm
      }

      if (framework %in% c("frequentist","both")) {
        freq_exp <- FreqSequentialExperiment$new(spec)
        freq_exp$run(data)
        final <- freq_exp$get_final()
        decisions$freq <- make_decision_freq(final, nrow(data),
                                              spec$target_n, spec$mde)
        decisions$freq$freq_results <- final
      }

      # ROI calculation on best estimate
      ate_est <- decisions$bayes$ate_estimate %||%
                 decisions$freq$ate %||% 0
      decisions$roi <- compute_experiment_roi(
        ate_estimate    = ate_est,
        baseline_rate   = mean(filter(data, variant=="control")$converted),
        monthly_users   = 80000
      )

      # Shrinkage if meta available
      if (!is.null(private$meta_)) {
        decisions$shrinkage <- private$meta_$shrinkage_estimate(
          domain       = spec$domain,
          observed_ate = ate_est,
          se_ate       = abs(ate_est) * 0.25
        )
      }

      private$history_[[spec$id]] <- decisions
      aee_log("INFO",
              glue("{spec$id}: Bayes={decisions$bayes$decision %||% 'N/A'}, ",
                   "Freq={decisions$freq$decision %||% 'N/A'}"),
              "DECISION")
      decisions
    },

    get_history  = function() private$history_,
    portfolio_summary = function() {
      imap_dfr(private$history_, function(d, id) {
        tibble(
          exp_id          = id,
          bayes_decision  = d$bayes$decision %||% NA_character_,
          freq_decision   = d$freq$decision  %||% NA_character_,
          ate_estimate    = d$bayes$ate_estimate %||% d$freq$ate %||% NA_real_,
          annual_value    = d$roi$annual_value %||% NA_real_,
          roi_multiple    = d$roi$roi_multiple %||% NA_real_
        )
      })
    }
  )
)
