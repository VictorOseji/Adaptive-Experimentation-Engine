# ── AEE: Synthetic Experiment Data ────────────────────────────────────────────
# Generates realistic A/B experiment data with:
#   • User-level features (segment, platform, tenure, country)
#   • Heterogeneous treatment effects by segment
#   • Multiple metrics: conversion, revenue, engagement, retention
#   • Temporal structure (daily arrivals, within-experiment carryover)
#   • Novelty effects (treatment effect decay)
#   • Multiple experiment types across product domains

library(tibble)
library(dplyr)
library(tidyr)
library(purrr)
library(lubridate)
library(glue)

# ── User population parameters ────────────────────────────────────────────────

SEGMENTS <- list(
  power_user     = list(n_frac=0.12, base_conv=0.38, base_rev=94,  base_engage=0.72,
                        price_sens=0.18, mde_multiplier=1.8),
  regular_user   = list(n_frac=0.35, base_conv=0.22, base_rev=42,  base_engage=0.45,
                        price_sens=0.45, mde_multiplier=1.0),
  casual_user    = list(n_frac=0.33, base_conv=0.08, base_rev=12,  base_engage=0.18,
                        price_sens=0.72, mde_multiplier=0.5),
  new_user       = list(n_frac=0.20, base_conv=0.04, base_rev=6,   base_engage=0.08,
                        price_sens=0.88, mde_multiplier=0.3)
)

PLATFORMS  <- c("web","ios","android")
COUNTRIES  <- c("GB","US","DE","FR","CA","AU","NL","SE")

# ── Experiment catalogue ──────────────────────────────────────────────────────

EXPERIMENTS <- list(
  EXP_001 = list(
    id              = "EXP-001",
    name            = "Checkout Flow Redesign",
    domain          = "checkout",
    hypothesis      = "Simplified 2-step checkout reduces friction and increases conversion",
    primary_metric  = "conversion_rate",
    secondary_metrics = c("revenue_per_user", "cart_abandonment"),
    true_ate        = 0.028,             # true conversion lift
    het_effects     = c(power_user=0.012, regular_user=0.031,
                        casual_user=0.042, new_user=0.055),
    mde             = 0.02,
    target_n        = 8000,
    n_variants      = 2,
    start_date      = "2024-01-15",
    design          = "standard_ab"
  ),
  EXP_002 = list(
    id              = "EXP-002",
    name            = "Personalised Email Subject Line (3-Arm)",
    domain          = "email",
    hypothesis      = "AI-personalised subject lines outperform template variants",
    primary_metric  = "email_open_rate",
    secondary_metrics = c("click_through_rate", "conversion_from_email"),
    true_ate        = c(v1=0.041, v2=0.018),  # relative to control
    het_effects     = list(
      v1 = c(power_user=0.052, regular_user=0.043, casual_user=0.035, new_user=0.028),
      v2 = c(power_user=0.015, regular_user=0.019, casual_user=0.020, new_user=0.018)
    ),
    mde             = 0.03,
    target_n        = 12000,
    n_variants      = 3,
    start_date      = "2024-02-01",
    design          = "multi_arm"
  ),
  EXP_003 = list(
    id              = "EXP-003",
    name            = "Pricing Page — Annual Discount Highlight",
    domain          = "pricing",
    hypothesis      = "Prominent annual discount increases plan upgrades and reduces churn",
    primary_metric  = "annual_plan_conversion",
    secondary_metrics = c("arpu_30d", "churn_30d"),
    true_ate        = 0.018,
    het_effects     = c(power_user=-0.005, regular_user=0.021,
                        casual_user=0.031, new_user=0.044),
    mde             = 0.015,
    target_n        = 15000,
    n_variants      = 2,
    start_date      = "2024-01-28",
    design          = "standard_ab"
  ),
  EXP_004 = list(
    id              = "EXP-004",
    name            = "Onboarding Checklist — Gamified vs Linear",
    domain          = "onboarding",
    hypothesis      = "Gamified onboarding increases 7-day activation and retention",
    primary_metric  = "activation_7d",
    secondary_metrics = c("retention_30d", "feature_depth_7d"),
    true_ate        = 0.055,
    het_effects     = c(power_user=0.008, regular_user=0.042,
                        casual_user=0.071, new_user=0.092),
    mde             = 0.04,
    target_n        = 6000,
    n_variants      = 2,
    start_date      = "2024-02-12",
    design          = "standard_ab"
  ),
  EXP_005 = list(
    id              = "EXP-005",
    name            = "Recommendation Algorithm — Collaborative vs Hybrid",
    domain          = "recommendations",
    hypothesis      = "Hybrid recommendations increase click-through and engagement",
    primary_metric  = "rec_ctr",
    secondary_metrics = c("session_depth", "conversion_from_rec"),
    true_ate        = 0.033,
    het_effects     = c(power_user=0.048, regular_user=0.035,
                        casual_user=0.022, new_user=0.012),
    mde             = 0.025,
    target_n        = 10000,
    n_variants      = 2,
    start_date      = "2024-03-01",
    design          = "standard_ab"
  ),
  EXP_006 = list(
    id              = "EXP-006",
    name            = "Support Chat — Proactive vs Reactive",
    domain          = "support",
    hypothesis      = "Proactive chat prompts reduce ticket volume and improve CSAT",
    primary_metric  = "csat_score",
    secondary_metrics = c("ticket_volume", "resolution_time"),
    true_ate        = 0.12,   # on 0–10 CSAT scale
    het_effects     = c(power_user=0.08, regular_user=0.13,
                        casual_user=0.18, new_user=0.21),
    mde             = 0.10,
    target_n        = 5000,
    n_variants      = 2,
    start_date      = "2024-02-20",
    design          = "standard_ab"
  )
)

# ── Generate user cohort for an experiment ────────────────────────────────────

generate_users <- function(n_total, seed) {
  set.seed(seed)
  seg_probs <- map_dbl(SEGMENTS, "n_frac")
  segs      <- sample(names(SEGMENTS), n_total, replace=TRUE, prob=seg_probs)

  tibble(
    user_id   = sprintf("U-%07d", seq_len(n_total)),
    segment   = segs,
    platform  = sample(PLATFORMS, n_total, replace=TRUE, prob=c(0.42,0.32,0.26)),
    country   = sample(COUNTRIES, n_total, replace=TRUE,
                       prob=c(0.28,0.25,0.14,0.11,0.08,0.06,0.05,0.03)),
    tenure_days  = pmax(0, round(rexp(n_total, 1/365))),
    device_score = runif(n_total),       # propensity covariate
    engagement_pre = clamp01(
      map_dbl(segs, ~ SEGMENTS[[.x]]$base_engage) + rnorm(n_total, 0, 0.08)
    )
  ) |>
    mutate(
      variant = sample(c("control","treatment"), n_total,
                       replace=TRUE, prob=c(0.5,0.5))
    )
}

# ── Generate outcomes for a standard A/B experiment ──────────────────────────

generate_outcomes_ab <- function(users, exp_spec, seed) {
  set.seed(seed + 1)
  n  <- nrow(users)

  # Look up true heterogeneous effect per segment
  het <- exp_spec$het_effects
  true_effect <- map_dbl(users$segment, ~ het[.x] %||% exp_spec$true_ate)

  base_conv <- map_dbl(users$segment, ~ SEGMENTS[[.x]]$base_conv)
  base_rev  <- map_dbl(users$segment, ~ SEGMENTS[[.x]]$base_rev)
  base_eng  <- users$engagement_pre
  is_trt    <- users$variant == "treatment"

  # Primary metric: conversion
  conv_prob <- clamp01(base_conv + is_trt * true_effect +
                         rnorm(n, 0, 0.02))
  converted <- rbinom(n, 1, conv_prob)

  # Revenue (conditional on conversion)
  revenue   <- ifelse(converted,
                      pmax(0, base_rev * (1 + is_trt * 0.15) +
                             rnorm(n, 0, base_rev*0.4)),
                      0)

  # Engagement score
  engagement <- clamp01(base_eng + is_trt * 0.04 + rnorm(n, 0, 0.06))

  # Novelty effect (decays over user arrival day)
  arrival_day <- sample(seq_len(28), n, replace=TRUE)  # days 1–28

  # 7-day retention
  retention_7d <- rbinom(n, 1,
    clamp01(base_conv * 0.7 + is_trt * true_effect * 0.8 + rnorm(n, 0, 0.03)))

  users |>
    mutate(
      arrival_day   = arrival_day,
      converted     = converted,
      revenue       = round(revenue, 2),
      engagement    = round(engagement, 4),
      retention_7d  = retention_7d,
      true_effect   = true_effect,
      experiment_id = exp_spec$id
    )
}

# ── Generate multi-arm experiment outcomes ────────────────────────────────────

generate_outcomes_multiarm <- function(users, exp_spec, seed) {
  set.seed(seed + 1)
  n        <- nrow(users)
  n_arms   <- exp_spec$n_variants
  arm_names <- c("control", paste0("treatment_", seq_len(n_arms-1)))

  # Re-assign variants for multi-arm
  users <- users |>
    mutate(variant = sample(arm_names, n, replace=TRUE))

  base_rate <- map_dbl(users$segment, ~ SEGMENTS[[.x]]$base_conv)

  ate_by_variant <- exp_spec$true_ate
  if (is.numeric(ate_by_variant) && length(ate_by_variant) == 1)
    ate_by_variant <- setNames(rep(ate_by_variant, n_arms-1),
                                paste0("v", seq_len(n_arms-1)))

  true_effect <- map_dbl(seq_len(n), function(i) {
    v <- users$variant[i]
    s <- users$segment[i]
    if (v == "control") return(0)
    vk <- str_remove(v, "treatment_")
    het <- exp_spec$het_effects[[paste0("v", vk)]]
    het[s] %||% ate_by_variant[[paste0("v", vk)]] %||% 0
  })

  metric <- clamp01(base_rate + true_effect + rnorm(n, 0, 0.025))

  users |>
    mutate(
      converted     = rbinom(n, 1, metric),
      revenue       = pmax(0, map_dbl(segment, ~SEGMENTS[[.x]]$base_rev) *
                             (1 + true_effect) + rnorm(n, 0, 8)),
      engagement    = clamp01(users$engagement_pre + true_effect * 0.6 + rnorm(n, 0, 0.05)),
      retention_7d  = rbinom(n, 1, clamp01(metric * 0.75)),
      true_effect   = true_effect,
      arrival_day   = sample(seq_len(28), n, replace=TRUE),
      experiment_id = exp_spec$id
    )
}

# ── Build all experiment datasets ─────────────────────────────────────────────

build_all_experiments <- function(seed = 42) {
  imap(EXPERIMENTS, function(exp, id) {
    n     <- exp$target_n
    users <- generate_users(n, seed = seed + which(names(EXPERIMENTS)==id))
    data  <- if (exp$design == "multi_arm") {
      generate_outcomes_multiarm(users, exp, seed)
    } else {
      generate_outcomes_ab(users, exp, seed)
    }
    list(spec=exp, data=data)
  })
}

# ── Historical experiment archive (for meta-learning) ─────────────────────────

build_experiment_archive <- function() {
  tibble(
    exp_id        = c("HIST-001","HIST-002","HIST-003","HIST-004","HIST-005",
                      "HIST-006","HIST-007","HIST-008"),
    domain        = c("checkout","email","pricing","onboarding",
                      "recommendations","support","checkout","email"),
    variant_name  = c("2-step checkout","Emoji subject lines","Bundle discount",
                      "Video onboarding","Collab filter v2","Proactive chat pilot",
                      "Guest checkout","Segmented nurture"),
    observed_ate  = c(0.031, 0.028, 0.019, 0.048, 0.022, 0.091, -0.008, 0.034),
    ci_lo         = c(0.018, 0.015, 0.007, 0.032, 0.009, 0.065, -0.019, 0.018),
    ci_hi         = c(0.044, 0.041, 0.031, 0.064, 0.035, 0.117, 0.003, 0.050),
    n_total       = c(9200, 11400, 14800, 5500, 9800, 4200, 8100, 13200),
    p_value       = c(0.001, 0.002, 0.008, 0.000, 0.014, 0.000, 0.220, 0.001),
    shipped       = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE),
    decision      = c("ship","ship","ship","ship","ship","ship","no_ship","ship"),
    primary_metric= c("conversion_rate","email_open_rate","annual_plan_conversion",
                      "activation_7d","rec_ctr","csat_score",
                      "conversion_rate","email_open_rate"),
    run_time_days = c(28, 21, 35, 18, 28, 24, 28, 25),
    power_at_close= c(0.89, 0.86, 0.82, 0.93, 0.78, 0.95, 0.44, 0.90)
  )
}
