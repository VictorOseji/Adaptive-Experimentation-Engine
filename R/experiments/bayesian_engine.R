# ── AEE: Bayesian Experiment Engine ───────────────────────────────────────────
# Implements:
#   1. BetaBinomialModel   — for conversion/binary metrics
#   2. NormalNormalModel   — for continuous metrics (revenue, engagement)
#   3. MultiArmBayesian    — for k-arm experiments with Thompson sampling
#   4. Sequential updating — accumulate data day-by-day, update posteriors
#   5. Decision rules      — probability of being best, expected loss,
#                            region of practical equivalence (ROPE)

library(R6)
library(tibble)
library(dplyr)
library(purrr)
library(glue)

# ── 1. Beta-Binomial model ────────────────────────────────────────────────────

BetaBinomialModel <- R6::R6Class("BetaBinomialModel",
  private = list(
    name_      = NULL,
    alpha0_    = NULL,
    beta0_     = NULL,
    arms_      = NULL   # named list: arm -> list(alpha, beta, n, successes)
  ),
  public = list(

    initialize = function(arm_names, alpha0 = 1, beta0 = 1) {
      private$name_   <- "BetaBinomial"
      private$alpha0_ <- alpha0
      private$beta0_  <- beta0
      private$arms_   <- setNames(
        map(arm_names, ~ list(alpha=alpha0, beta=beta0, n=0L, s=0L)),
        arm_names
      )
    },

    update = function(arm, successes, trials) {
      if (!arm %in% names(private$arms_))
        stop(glue("Unknown arm: {arm}"))
      a      <- private$arms_[[arm]]
      a$alpha <- a$alpha + successes
      a$beta  <- a$beta  + (trials - successes)
      a$n     <- a$n     + trials
      a$s     <- a$s     + successes
      private$arms_[[arm]] <- a
      invisible(self)
    },

    update_batch = function(data_df) {
      # data_df: arm, successes, trials
      purrr::pwalk(data_df, function(arm, successes, trials, ...)
        self$update(arm, successes, trials))
      invisible(self)
    },

    posterior_summary = function(n_sim = 50000) {
      arm_names <- names(private$arms_)
      # Sample from each posterior
      samples <- map(private$arms_, function(a)
        rbeta(n_sim, a$alpha, a$beta))

      mat     <- do.call(cbind, samples)
      best    <- max.col(mat)
      p_best  <- table(best) / n_sim

      imap_dfr(private$arms_, function(a, nm) {
        ci <- beta_ci(a$alpha, a$beta)
        tibble(
          arm            = nm,
          n              = a$n,
          successes      = a$s,
          observed_rate  = a$s / max(a$n, 1),
          posterior_mean = beta_mean(a$alpha, a$beta),
          posterior_sd   = sqrt(beta_var(a$alpha, a$beta)),
          ci_lo_95       = ci[1],
          ci_hi_95       = ci[2],
          prob_best      = unname(p_best[which(arm_names==nm)] / n_sim) %||% 0
        )
      })
    },

    expected_loss = function(reference_arm = "control", n_sim = 50000) {
      samps <- map(private$arms_, function(a) rbeta(n_sim, a$alpha, a$beta))
      ref   <- samps[[reference_arm]]
      map_dfr(names(samps), function(nm) {
        if (nm == reference_arm) return(tibble(arm=nm, expected_loss=0))
        s <- samps[[nm]]
        tibble(arm=nm, expected_loss=mean(pmax(0, ref - s)))
      })
    },

    rope_probability = function(arm, reference_arm="control",
                                 rope_lo=-0.01, rope_hi=0.01, n_sim=50000) {
      a1 <- private$arms_[[arm]]
      a2 <- private$arms_[[reference_arm]]
      d  <- rbeta(n_sim, a1$alpha, a1$beta) - rbeta(n_sim, a2$alpha, a2$beta)
      list(
        p_rope     = mean(d >= rope_lo & d <= rope_hi),
        p_positive = mean(d > rope_hi),
        p_negative = mean(d < rope_lo)
      )
    },

    get_arm    = function(arm) private$arms_[[arm]],
    arm_names  = function() names(private$arms_)
  )
)

# ── 2. Normal-Normal model (continuous metrics) ───────────────────────────────

NormalNormalModel <- R6::R6Class("NormalNormalModel",
  private = list(arms_ = NULL),
  public  = list(

    initialize = function(arm_names, mu0=0, kappa0=0.5, alpha0=3, beta0=1) {
      private$arms_ <- setNames(
        map(arm_names, ~ list(mu0=mu0, kappa0=kappa0, alpha0=alpha0, beta0=beta0,
                               mu_n=mu0, kappa_n=kappa0, alpha_n=alpha0, beta_n=beta0,
                               n=0L, obs=numeric(0))),
        arm_names
      )
    },

    update = function(arm, new_obs) {
      a   <- private$arms_[[arm]]
      all_obs <- c(a$obs, new_obs)
      upd <- normal_update(a$mu0, a$kappa0, a$alpha0, a$beta0, all_obs)
      private$arms_[[arm]] <- c(a[c("mu0","kappa0","alpha0","beta0")],
                                 upd, list(n=length(all_obs), obs=all_obs))
      invisible(self)
    },

    posterior_summary = function(n_sim=30000) {
      arm_names <- names(private$arms_)
      # Sample from Normal-InvGamma posterior predictive
      samples <- map(private$arms_, function(a) {
        sig2 <- 1 / rgamma(n_sim, a$alpha_n, a$beta_n)
        rnorm(n_sim, a$mu_n, sqrt(sig2 / a$kappa_n))
      })
      mat  <- do.call(cbind, samples)
      best <- max.col(mat)
      p_b  <- table(best) / n_sim

      imap_dfr(private$arms_, function(a, nm) {
        tibble(
          arm           = nm,
          n             = a$n,
          observed_mean = if(a$n > 0) mean(a$obs) else NA_real_,
          posterior_mean= a$mu_n,
          posterior_sd  = a$post_sd %||% NA_real_,
          prob_best     = unname(p_b[which(arm_names==nm)] / n_sim) %||% 0
        )
      })
    },

    arm_names = function() names(private$arms_)
  )
)

# ── 3. Multi-arm Thompson sampling ────────────────────────────────────────────

ThompsonSampler <- R6::R6Class("ThompsonSampler",
  private = list(model_ = NULL, history_ = list()),
  public  = list(

    initialize = function(arm_names, metric_type = "binary") {
      private$model_ <- if (metric_type == "binary") {
        BetaBinomialModel$new(arm_names)
      } else {
        NormalNormalModel$new(arm_names)
      }
      aee_log("INFO",
              glue("ThompsonSampler: {length(arm_names)} arms [{metric_type}]."),
              "THOMPSON")
    },

    # Recommend allocation fractions for next batch
    recommend_allocation = function(n_next_batch = 1000, n_sim = 10000) {
      sm    <- private$model_$posterior_summary(n_sim = n_sim)
      probs <- sm$prob_best
      names(probs) <- sm$arm

      # Thompson allocation: weight by P(best)
      w     <- pmax(0.05, probs)   # floor at 5% to ensure exploration
      w     <- w / sum(w)

      aee_log("DEBUG",
              glue("Allocation: {paste(names(w), round(w,3), sep='=', collapse=', ')}"),
              "THOMPSON")
      list(weights=w, n_per_arm=round(w * n_next_batch))
    },

    update = function(arm, data) {
      if (inherits(private$model_, "BetaBinomialModel")) {
        if (is.data.frame(data)) {
          private$model_$update_batch(data)
        } else {
          private$model_$update(arm, sum(data), length(data))
        }
      } else {
        private$model_$update(arm, data)
      }
      private$history_[[length(private$history_)+1]] <-
        list(arm=arm, t=Sys.time())
      invisible(self)
    },

    summary = function() private$model_$posterior_summary(),

    get_model = function() private$model_
  )
)

# ── 4. Sequential Bayesian experiment runner ─────────────────────────────────

BayesianExperiment <- R6::R6Class("BayesianExperiment",
  private = list(
    spec_       = NULL,
    model_      = NULL,
    timeline_   = list(),    # snapshot per day
    final_      = NULL,
    stopped_at_ = NA_integer_
  ),
  public = list(

    initialize = function(exp_spec, prior_alpha=1, prior_beta=1) {
      private$spec_  <- exp_spec
      arm_names      <- c("control", paste0("treatment_",
                           seq_len(exp_spec$n_variants - 1)))
      if (exp_spec$n_variants == 2) arm_names <- c("control","treatment")
      private$model_ <- BetaBinomialModel$new(arm_names,
                                               prior_alpha, prior_beta)
      aee_log("INFO",
              glue("BayesianExperiment: {exp_spec$id} — {exp_spec$name}"),
              "BAYES_EXP")
    },

    # Feed in one day of data at a time
    run_sequential = function(experiment_data,
                               stop_threshold   = 0.95,
                               max_loss_thresh  = 0.005,
                               min_n_per_arm    = 200) {
      data       <- experiment_data
      days       <- sort(unique(data$arrival_day))
      n_arms     <- length(private$model_$arm_names())
      arm_names  <- private$model_$arm_names()

      for (d in days) {
        day_data <- filter(data, arrival_day <= d)

        # Build update table
        update_tbl <- day_data |>
          group_by(variant) |>
          summarise(successes=sum(converted), trials=n(), .groups="drop") |>
          rename(arm=variant)

        # Re-init model with full data to date (cumulative)
        mdl <- BetaBinomialModel$new(arm_names)
        mdl$update_batch(update_tbl)

        sm   <- mdl$posterior_summary()
        loss <- mdl$expected_loss()

        private$timeline_[[length(private$timeline_)+1]] <- list(
          day       = d,
          summary   = sm,
          loss      = loss,
          n_total   = nrow(day_data)
        )

        # Stopping rules
        n_per_arm <- sm |> group_by(arm) |> summarise(n=first(n)) |> pull(n)
        if (any(n_per_arm < min_n_per_arm)) next

        # Winner declared if P(best) exceeds threshold
        best_arm <- sm$arm[which.max(sm$prob_best)]
        if (max(sm$prob_best) >= stop_threshold) {
          best_loss <- loss$expected_loss[loss$arm == best_arm]
          if (best_loss <= max_loss_thresh) {
            private$stopped_at_ <- d
            aee_log("INFO",
                    glue("{private$spec_$id} STOPPED at day {d}: ",
                         "winner={best_arm}, P(best)={round(max(sm$prob_best),3)}"),
                    "BAYES_EXP")
            break
          }
        }
      }

      # Final update with all data
      final_tbl <- data |>
        group_by(variant) |>
        summarise(successes=sum(converted), trials=n(), .groups="drop") |>
        rename(arm=variant)
      mdl_final <- BetaBinomialModel$new(arm_names)
      mdl_final$update_batch(final_tbl)
      private$final_  <- mdl_final
      private$model_  <- mdl_final

      aee_log("INFO",
              glue("{private$spec_$id} complete. ",
                   "{length(private$timeline_)} day snapshots recorded."),
              "BAYES_EXP")
      invisible(self)
    },

    get_summary       = function() private$final_$posterior_summary(),
    get_timeline      = function() private$timeline_,
    get_spec          = function() private$spec_,
    stopped_at        = function() private$stopped_at_,
    get_expected_loss = function() private$final_$expected_loss(),
    get_rope          = function(arm, ...) private$final_$rope_probability(arm, ...)
  )
)
