# AEE — Adaptive Experimentation Engine

> From static A/B tests to a full causal inference stack: Bayesian sequential
> testing, CUPED variance reduction, heterogeneous treatment effects, meta-learning,
> and portfolio optimisation — all in R.

---

## What this is

A production-grade experimentation platform covering:

| Layer | Method | Purpose |
|---|---|---|
| **Bayesian** | Beta-Binomial, Normal-Normal | Sequential posterior with stopping rules |
| **Frequentist** | z-test, t-test, O'Brien-Fleming | Classical group-sequential design |
| **Always-valid** | mSPRT martingale | Continuous monitoring without α inflation |
| **Variance reduction** | CUPED | Pre-experiment covariate adjustment |
| **Causal** | Diff-in-diff, IV/2SLS, Synthetic Control | Quasi-experimental identification |
| **Heterogeneity** | S-learner CATE | HTE by segment / platform / country |
| **Bandits** | Thompson Sampling | Adaptive allocation for multi-arm |
| **Decisions** | Expected loss, ROPE | Principled ship/no-ship/extend |
| **Meta-learning** | James-Stein shrinkage | Empirical Bayes priors from history |
| **Portfolio** | ROI + prioritisation | Which experiments to run and when |

---

## 6 Live Experiments

| ID | Name | Domain | True ATE | Design |
|---|---|---|---|---|
| EXP-001 | Checkout Flow Redesign | checkout | +2.8pp | Standard A/B |
| EXP-002 | AI Email Subject Lines | email | v1:+4.1pp, v2:+1.8pp | 3-arm multi |
| EXP-003 | Annual Discount Highlight | pricing | +1.8pp | Standard A/B |
| EXP-004 | Gamified Onboarding | onboarding | +5.5pp | Standard A/B |
| EXP-005 | Hybrid Recommendations | recommendations | +3.3pp | Standard A/B |
| EXP-006 | Proactive Support Chat | support | +0.12 CSAT | Standard A/B |

All have embedded heterogeneous treatment effects by `segment` (power_user, regular_user, casual_user, new_user).

---

## Quick Start

```r
pak::pak(c("R6","tibble","dplyr","tidyr","purrr","lubridate","ggplot2",
           "glue","stringr","scales","cli","here",
           "targets","tarchetypes","shiny","bslib","DT","plotly","testthat"))

source("R/orchestrator.R")
orch <- run_aee()           # runs full pipeline and prints summary

# Individual analysis
orch$plot_sequential_posteriors("EXP_001")
orch$plot_cate_heatmap("EXP_001")
orch$plot_portfolio_roi()
orch$run_causal_analysis("EXP_001")  # CUPED + CATE + subgroups + novelty

# targets
targets::tar_make()

# Shiny
shiny::runApp("dashboard/app.R")

# Tests (55+)
testthat::test_file("tests/test_aee.R")
```

---

## Project Structure

```
aee/
├── R/
│   ├── data/
│   │   └── synthetic_data.R     ← 6 experiments, historical archive, users
│   ├── experiments/
│   │   ├── bayesian_engine.R    ← BetaBinomial, NormalNormal, Thompson, BayesianExperiment
│   │   └── frequentist_engine.R ← z-test, t-test, SPRT, mSPRT, O'Brien-Fleming
│   ├── inference/
│   │   └── causal_methods.R     ← CUPED, DiD, IV/2SLS, Synth Control, CATE, novelty
│   ├── agents/
│   │   └── decision_engine.R    ← Ship/extend/no-ship, ROI, portfolio, MetaLearner
│   ├── orchestrator.R           ← AEEOrchestrator R6, run_aee()
│   └── utils.R                  ← Stats primitives, stopping rules, logging
├── dashboard/app.R              ← 7-tab Shiny
├── tests/test_aee.R             ← 55+ tests
├── _targets.R
└── DESCRIPTION
```

---

## Stopping Rule Philosophy

| Signal | Rule | Action |
|---|---|---|
| P(treatment best) ≥ 0.95 AND E[loss] ≤ 0.005 | **SHIP** | Deploy immediately |
| O'Brien-Fleming boundary crossed (frequentist) | **SHIP** | With FWER ≤ α |
| P(treatment best) ∈ [0.80, 0.95) | **EXTEND** | Gather more data |
| P(treatment best) < 0.50 | **NO_SHIP** | Treatment likely worse |
| N_max reached, p ≥ 0.05 | **NO_SHIP** | Insufficient evidence |

Always-valid mSPRT provides continuous monitoring between planned looks without inflating false positive rate.
