# ── _targets.R ────────────────────────────────────────────────────────────────

library(targets)
library(tarchetypes)

tar_option_set(
  packages = c("tibble","dplyr","tidyr","purrr","lubridate","ggplot2",
               "glue","stringr","R6","here","scales","cli"),
  format = "rds", error = "continue"
)

lapply(list.files("R", "\\.R$", recursive=TRUE, full.names=TRUE), source)

list(
  tar_target(experiments,    build_all_experiments()),
  tar_target(archive,        build_experiment_archive()),
  tar_target(meta,           MetaLearner$new(archive)),
  tar_target(decision_engine,DecisionEngine$new(meta)),

  # Analyse each experiment
  tar_target(res_001, decision_engine$decide(experiments$EXP_001, "both")),
  tar_target(res_002, decision_engine$decide(experiments$EXP_002, "both")),
  tar_target(res_003, decision_engine$decide(experiments$EXP_003, "both")),
  tar_target(res_004, decision_engine$decide(experiments$EXP_004, "both")),
  tar_target(res_005, decision_engine$decide(experiments$EXP_005, "both")),
  tar_target(res_006, decision_engine$decide(experiments$EXP_006, "both")),

  # Portfolio summary
  tar_target(portfolio, decision_engine$portfolio_summary()),

  # Causal analysis on primary experiment
  tar_target(analyst,  CausalAnalyst$new()),
  tar_target(cuped_001, analyst$cuped(experiments$EXP_001$data)),
  tar_target(cate_001,  analyst$cate(experiments$EXP_001$data)),
  tar_target(subg_001,  analyst$subgroups(experiments$EXP_001$data)),
  tar_target(novelty_001, analyst$novelty(experiments$EXP_001$data)),

  tar_quarto(aee_report, "docs/aee_report.qmd", quiet=FALSE)
)
