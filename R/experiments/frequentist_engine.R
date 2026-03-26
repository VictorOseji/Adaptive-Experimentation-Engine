# ── AEE: Frequentist Experiment Engine ────────────────────────────────────────
# Implements:
#   1. Standard z/t-test analysis (fixed-sample)
#   2. Sequential SPRT           (continuous monitoring with guarantees)
#   3. mSPRT always-valid p-values
#   4. Multiple testing correction (Bonferroni, BH, Holm)
#   5. Group-sequential design   (O'Brien-Fleming boundaries)
#   6. Interleaved sequential runner (day-by-day with stopping)

library(R6)
library(tibble)
library(dplyr)
library(tidyr)
library(purrr)
library(glue)

# ── Fixed-sample analysis ─────────────────────────────────────────────────────

analyse_fixed <- function(data_df, metric = "converted",
                           control_arm = "control",
                           reference_date = NULL) {

  arms <- unique(data_df$variant)
  ctrl <- filter(data_df, variant == control_arm)

  map_dfr(setdiff(arms, control_arm), function(trt_name) {
    trt <- filter(data_df, variant == trt_name)

    if (is.numeric(data_df[[metric]]) &&
        length(unique(data_df[[metric]])) > 2) {
      # Continuous metric → t-test
      res <- t_test_means(ctrl[[metric]], trt[[metric]])
      tibble(
        control   = control_arm,
        treatment = trt_name,
        metric    = metric,
        n_ctrl    = nrow(ctrl),
        n_trt     = nrow(trt),
        mean_ctrl = mean(ctrl[[metric]], na.rm=TRUE),
        mean_trt  = mean(trt[[metric]], na.rm=TRUE),
        ate       = res$diff,
        ci_lo     = res$ci_lo,
        ci_hi     = res$ci_hi,
        t_stat    = res$t_stat,
        p_value   = res$p_value,
        test_type = "t_test",
        significant_05 = res$p_value < 0.05,
        relative_lift  = relative_lift(mean(ctrl[[metric]], na.rm=TRUE),
                                        mean(trt[[metric]], na.rm=TRUE))
      )
    } else {
      # Binary metric → z-test for proportions
      x_ctrl <- sum(ctrl[[metric]], na.rm=TRUE)
      x_trt  <- sum(trt[[metric]], na.rm=TRUE)
      res    <- z_test_prop(x_ctrl, nrow(ctrl), x_trt, nrow(trt))
      tibble(
        control   = control_arm,
        treatment = trt_name,
        metric    = metric,
        n_ctrl    = nrow(ctrl),
        n_trt     = nrow(trt),
        mean_ctrl = x_ctrl / nrow(ctrl),
        mean_trt  = x_trt  / nrow(trt),
        ate       = res$diff,
        ci_lo     = res$ci_lo,
        ci_hi     = res$ci_hi,
        z_stat    = res$z,
        p_value   = res$p_value,
        test_type = "z_test",
        significant_05 = res$p_value < 0.05,
        relative_lift  = relative_lift(x_ctrl/nrow(ctrl), x_trt/nrow(trt))
      )
    }
  })
}

# ── Multiple testing correction ───────────────────────────────────────────────

apply_mht_correction <- function(results_df, method = "BH") {
  results_df |>
    mutate(
      p_adjusted = p.adjust(p_value, method = method),
      sig_adjusted = p_adjusted < 0.05,
      correction_method = method
    )
}

# ── Group-sequential design (O'Brien-Fleming) ─────────────────────────────────

build_gsdesign <- function(n_max, n_looks, alpha=0.05, power=0.80) {
  look_times <- seq(1/n_looks, 1, length.out=n_looks)
  n_at_look  <- round(look_times * n_max)
  alpha_spent <- diff(c(0, pmin(alpha,
    2*(1 - pnorm(qnorm(1-alpha/2) / sqrt(look_times + 1e-9))))))

  tibble(
    look_number = seq_len(n_looks),
    look_time   = look_times,
    n_total     = n_at_look,
    alpha_spent = alpha_spent,
    z_boundary  = qnorm(1 - alpha_spent / 2),
    p_boundary  = alpha_spent
  )
}

# ── Sequential experiment runner ──────────────────────────────────────────────

FreqSequentialExperiment <- R6::R6Class("FreqSequentialExperiment",
  private = list(
    spec_       = NULL,
    gsdesign_   = NULL,
    timeline_   = list(),
    stopped_at_ = NA_integer_,
    final_res_  = NULL
  ),
  public = list(

    initialize = function(exp_spec, n_looks = 5) {
      private$spec_     <- exp_spec
      private$gsdesign_ <- build_gsdesign(exp_spec$target_n, n_looks,
                                           alpha=0.05, power=0.80)
      aee_log("INFO",
              glue("FreqSequential: {exp_spec$id} [{n_looks} looks, ",
                   "N_max={exp_spec$target_n}]"),
              "FREQ_SEQ")
    },

    run = function(experiment_data, metric = "converted") {
      data      <- experiment_data
      gs        <- private$gsdesign_
      look_ns   <- gs$n_total
      arm_names <- setdiff(unique(data$variant), "control")

      for (li in seq_len(nrow(gs))) {
        n_now    <- look_ns[li]
        day_cut  <- data |>
          arrange(arrival_day) |>
          slice_head(n = n_now)

        results <- analyse_fixed(day_cut, metric)
        results <- results |>
          mutate(
            look_number = li,
            n_at_look   = n_now,
            z_boundary  = gs$z_boundary[li],
            p_boundary  = gs$p_boundary[li],
            crossed_boundary = abs(z_stat %||% qnorm(1-p_value/2)) >
                               gs$z_boundary[li]
          )

        private$timeline_[[li]] <- list(
          look=li, n=n_now, results=results
        )

        # Check crossing
        if (any(results$crossed_boundary, na.rm=TRUE)) {
          private$stopped_at_ <- li
          aee_log("INFO",
                  glue("{private$spec_$id} boundary crossed at look {li} (N={n_now})."),
                  "FREQ_SEQ")
          break
        }
      }

      # Final analysis on all data
      private$final_res_ <- analyse_fixed(data, metric)
      aee_log("INFO",
              glue("{private$spec_$id} complete. ",
                   "{length(private$timeline_)} looks completed."),
              "FREQ_SEQ")
      invisible(self)
    },

    # mSPRT always-valid p-values day by day
    run_anytime = function(experiment_data, metric = "converted",
                            sigma_prior = 0.05) {
      data     <- experiment_data
      days     <- sort(unique(data$arrival_day))
      ctrl_obs <- filter(data, variant == "control")[[metric]]
      trt_obs  <- filter(data, variant == "treatment")[[metric]]

      day_results <- map_dfr(days, function(d) {
        cc  <- filter(data, variant=="control",   arrival_day<=d)[[metric]]
        tt  <- filter(data, variant=="treatment", arrival_day<=d)[[metric]]
        diffs <- tt[seq_len(min(length(tt),length(cc)))] -
                 cc[seq_len(min(length(tt),length(cc)))]
        if (!length(diffs)) return(NULL)
        p_av  <- tail(msprt_pvalue(diffs, sigma=sd(diffs)+1e-9), 1)
        tibble(day=d, n_total=length(cc)+length(tt),
               mean_ctrl=mean(cc), mean_trt=mean(tt),
               ate=mean(tt)-mean(cc),
               anytime_pvalue=p_av,
               sig_anytime=p_av<0.05)
      })

      private$timeline_ <- list(anytime=day_results)
      day_results
    },

    get_timeline  = function() private$timeline_,
    get_gsdesign  = function() private$gsdesign_,
    get_final     = function() private$final_res_,
    get_spec      = function() private$spec_,
    stopped_at    = function() private$stopped_at_
  )
)

# ── Subgroup / heterogeneous effects analysis ─────────────────────────────────

analyse_subgroups <- function(data_df, metric="converted",
                               subgroup_vars=c("segment","platform","country"),
                               control_arm="control") {

  map_dfr(subgroup_vars, function(sg_var) {
    sg_levels <- unique(data_df[[sg_var]])
    map_dfr(sg_levels, function(lvl) {
      sub <- filter(data_df, .data[[sg_var]] == lvl)
      if (nrow(sub) < 50) return(NULL)
      res <- analyse_fixed(sub, metric, control_arm)
      res |> mutate(subgroup_var=sg_var, subgroup_value=as.character(lvl))
    })
  })
}

# ── CUSUM for ongoing metric monitoring ───────────────────────────────────────

cusum_monitor <- function(x, target_mean, sigma, k=0.5, h=5) {
  n   <- length(x)
  C_p <- numeric(n); C_n <- numeric(n)
  for (i in seq_len(n)) {
    z    <- (x[i] - target_mean) / sigma
    C_p[i] <- max(0, (C_p[max(1,i-1)] + z - k))
    C_n[i] <- max(0, (C_n[max(1,i-1)] - z - k))
  }
  tibble(
    t        = seq_len(n),
    value    = x,
    cusum_pos= C_p,
    cusum_neg= C_n,
    alert    = C_p > h | C_n > h,
    alert_dir= case_when(C_p > h ~ "upward_shift", C_n > h ~ "downward_shift",
                         TRUE ~ "none")
  )
}
