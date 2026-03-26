# ── AEE Orchestrator ──────────────────────────────────────────────────────────

library(R6)
library(dplyr)
library(purrr)
library(ggplot2)
library(tidyr)
library(glue)
library(scales)
library(here)

source(here::here("R/utils.R"))
source(here::here("R/data/synthetic_data.R"))
source(here::here("R/experiments/bayesian_engine.R"))
source(here::here("R/experiments/frequentist_engine.R"))
source(here::here("R/inference/causal_methods.R"))
source(here::here("R/agents/decision_engine.R"))

AEEOrchestrator <- R6::R6Class("AEEOrchestrator",
  private = list(
    experiments_  = NULL,
    archive_      = NULL,
    meta_         = NULL,
    decision_eng_ = NULL,
    causal_       = NULL,
    results_      = list(),
    run_at_       = NULL
  ),
  public = list(

    load = function(seed = 42) {
      aee_log("INFO", "Building experiment datasets.", "ORCH")
      private$experiments_ <- build_all_experiments(seed)
      private$archive_     <- build_experiment_archive()
      private$meta_        <- MetaLearner$new(private$archive_)
      private$decision_eng_<- DecisionEngine$new(private$meta_)
      private$causal_      <- CausalAnalyst$new()
      aee_log("INFO",
              glue("{length(private$experiments_)} experiments loaded. ",
                   "Meta-learner fitted on ",
                   "{nrow(private$archive_)} historical records."),
              "ORCH")
      invisible(self)
    },

    run_experiment = function(exp_id, framework = "both") {
      exp <- private$experiments_[[exp_id]]
      aee_log("INFO", glue("Running {exp_id}: {exp$spec$name}"), "ORCH")
      decisions <- private$decision_eng_$decide(exp, framework)
      private$results_[[exp_id]] <- list(
        spec      = exp$spec,
        data      = exp$data,
        decisions = decisions
      )
      invisible(self)
    },

    run_all = function(seed = 42, framework = "both") {
      private$run_at_ <- Sys.time()
      self$load(seed)
      walk(names(private$experiments_), ~ self$run_experiment(.x, framework))
      aee_log("INFO", "All experiments processed.", "ORCH")
      invisible(self)
    },

    # ── Causal analysis on a single experiment ───────────────────────────────

    run_causal_analysis = function(exp_id) {
      r <- private$results_[[exp_id]]
      if (is.null(r)) stop(glue("{exp_id} not run yet."))
      list(
        cuped     = private$causal_$cuped(r$data),
        cate      = private$causal_$cate(r$data),
        subgroups = private$causal_$subgroups(r$data),
        novelty   = private$causal_$novelty(r$data)
      )
    },

    # ── Report ───────────────────────────────────────────────────────────────

    print_report = function() {
      cat(self$generate_report())
    },

    generate_report = function() {
      sep1 <- strrep("─", 64); sep2 <- strrep("═", 64)
      port <- private$decision_eng_$portfolio_summary()

      glue(
        "\n{sep2}\n",
        "  ADAPTIVE EXPERIMENTATION ENGINE (AEE)\n",
        "  Run: {format(private$run_at_, '%Y-%m-%d %H:%M:%S')}\n",
        "{sep2}\n\n",

        "EXPERIMENT PORTFOLIO SUMMARY\n{sep1}\n",
        paste(glue_data(port,
          "  {exp_id}: Bayes={bayes_decision} | Freq={freq_decision} | ",
          "ATE={round(ate_estimate,4)} | £{comma(round(annual_value,0))}/yr | ",
          "ROI {roi_multiple}×"),
          collapse="\n"), "\n\n",

        "HISTORICAL EXPERIMENTS (META-LEARNING BASE)\n{sep1}\n",
        paste(private$meta_$domain_summary() |>
          glue_data("  {domain}: {n_exps} exps, mean ATE={round(mean_ate,3)}, ",
                    "ship rate={round(ship_rate*100,0)}%"),
          collapse="\n"), "\n\n",

        "QUICK REFERENCE\n{sep1}\n",
        "  Bayesian criteria : P(best) ≥ 0.95, E[loss] ≤ 0.005\n",
        "  Sequential design : O'Brien-Fleming with 5 interim looks\n",
        "  CUPED             : pre-experiment covariate adjustment\n",
        "  CATE              : S-learner HTE by segment/platform/tenure\n",
        "  Meta-learning     : James-Stein shrinkage toward domain prior\n",
        "{sep2}\n"
      )
    },

    # ── Visualisations ────────────────────────────────────────────────────────

    plot_sequential_posteriors = function(exp_id) {
      r    <- private$results_[[exp_id]]
      if (is.null(r)) stop("Run experiment first.")
      spec <- r$spec

      # Re-run Bayesian to get timeline
      bay  <- BayesianExperiment$new(spec)
      bay$run_sequential(r$data)
      tl   <- bay$get_timeline()

      timeline_df <- map_dfr(tl, function(snap) {
        snap$summary |> mutate(day=snap$day)
      })

      ggplot(timeline_df, aes(day, posterior_mean,
                               colour=arm, fill=arm)) +
        geom_ribbon(aes(ymin=ci_lo_95, ymax=ci_hi_95), alpha=0.12,
                    colour=NA) +
        geom_line(linewidth=0.9) +
        geom_point(size=2) +
        {if (!is.na(bay$stopped_at()))
          geom_vline(xintercept=bay$stopped_at(), linetype="dashed",
                     colour="grey50")} +
        scale_colour_manual(values=c(control="#1B3A6B",treatment="#C0392B")) +
        scale_fill_manual(  values=c(control="#1B3A6B",treatment="#C0392B")) +
        labs(
          title    = glue("Sequential Bayesian: {spec$name}"),
          subtitle = glue("Stopped at day {bay$stopped_at() %||% 'not stopped'} | ",
                          "Primary metric: {spec$primary_metric}"),
          x="Day", y="Posterior mean conversion rate",
          colour=NULL, fill=NULL
        ) +
        theme_minimal(base_size=11) +
        theme(legend.position="bottom")
    },

    plot_cate_heatmap = function(exp_id) {
      r    <- private$results_[[exp_id]]
      if (is.null(r)) stop("Run experiment first.")
      cate <- private$causal_$cate(r$data)

      ggplot(cate, aes(segment, "CATE", fill=mean_cate)) +
        geom_tile(colour="white", linewidth=0.5) +
        geom_text(aes(label=sprintf("%+.3f", mean_cate)),
                  size=3.5, fontface="bold") +
        scale_fill_gradient2(low="#C0392B", mid="white", high="#1B3A6B",
                             midpoint=0, name="Mean CATE") +
        labs(
          title    = glue("Heterogeneous Treatment Effects: {r$spec$name}"),
          subtitle = "S-learner CATE by customer segment",
          x="Segment", y=NULL
        ) +
        theme_minimal(base_size=11) +
        theme(panel.grid=element_blank(), legend.position="right",
              axis.text.y=element_blank())
    },

    plot_portfolio_roi = function() {
      port <- private$decision_eng_$portfolio_summary() |>
        arrange(desc(roi_multiple)) |>
        mutate(exp_id = forcats::fct_inorder(exp_id))

      ggplot(port, aes(exp_id, annual_value/1e3,
                        fill=bayes_decision)) +
        geom_col(alpha=0.85) +
        geom_text(aes(label=glue("{roi_multiple}×")),
                  vjust=-0.4, size=3.2) +
        scale_fill_manual(
          values=c(SHIP="#27AE60", NO_SHIP="#C0392B", EXTEND="#E67E22"),
          name="Decision"
        ) +
        scale_y_continuous(labels=label_dollar(prefix="£", suffix="k")) +
        labs(
          title    = "Experiment Portfolio — Annual Revenue Impact",
          subtitle = "Label = ROI multiple. Colour = Bayesian decision.",
          x=NULL, y="Annual Value (£k)"
        ) +
        theme_minimal(base_size=11) +
        theme(legend.position="bottom")
    },

    plot_prob_best_timeline = function(exp_id) {
      r   <- private$results_[[exp_id]]
      if (is.null(r)) stop("Run experiment first.")
      bay <- BayesianExperiment$new(r$spec)
      bay$run_sequential(r$data)
      tl  <- bay$get_timeline()

      pb_df <- map_dfr(tl, function(snap) {
        snap$summary |>
          select(arm, prob_best, n) |>
          mutate(day=snap$day)
      })

      ggplot(pb_df, aes(day, prob_best, colour=arm)) +
        geom_line(linewidth=0.9) +
        geom_hline(yintercept=0.95, linetype="dashed", colour="grey40") +
        annotate("text", x=min(pb_df$day), y=0.96,
                 label="Ship threshold (0.95)", hjust=0, size=3, colour="grey40") +
        scale_colour_manual(values=c(control="#1B3A6B",treatment="#C0392B")) +
        scale_y_continuous(limits=c(0,1), labels=percent_format()) +
        labs(
          title  = glue("P(Best Arm) Over Time: {r$spec$name}"),
          x="Day", y="Posterior P(best)", colour=NULL
        ) +
        theme_minimal(base_size=11) +
        theme(legend.position="bottom")
    },

    # ── Accessors ─────────────────────────────────────────────────────────────

    get_result    = function(id) private$results_[[id]],
    get_all       = function() private$results_,
    get_meta      = function() private$meta_,
    get_portfolio = function() private$decision_eng_$portfolio_summary(),
    get_archive   = function() private$archive_
  )
)

# ── Entry point ───────────────────────────────────────────────────────────────

run_aee <- function(seed=42, framework="both", print_report=TRUE) {
  orch <- AEEOrchestrator$new()
  orch$run_all(seed=seed, framework=framework)
  if (print_report) orch$print_report()
  invisible(orch)
}
