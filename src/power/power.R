# ------------library-----------------
library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(lme4)
library(emmeans)


# ------------power analysis: log T75 for identification and adjusted introspection---------------
# Source this script to see the tables in R and the power curves in the Plots pane.
# N is the number of participants with two usable thresholds in a future study.
# The simulation starts with fitted thresholds. It does not simulate new trials.
participant_n <- c(
  10:30,
  seq(35, 60, by = 5)
)

alpha <- 0.05
n_sim <- as.integer(Sys.getenv("POWER_NSIM", "100000"))
simulation_seed <- 20261213L
part2_guess_seed <- 42

# Keep the pilot variances fixed when reducing the mean log ratio.
# The zero effect checks the false-positive rate.
gap_scales <- c(1, 0.75, 0.50, 0)

# ------------set working path---------------
# Locate the trial data without changing the current working directory.
project_paths <- c(
  ".",
  "..",
  "../..",
  "D:/OneDrive/projects/perceptual_experience"
)

trial_files <- file.path(
  project_paths,
  "data_preprocessed",
  "data_introspection_2task.csv"
)

trial_file <- trial_files[file.exists(trial_files)][1]

if (is.na(trial_file)) {
  stop("Cannot find data_preprocessed/data_introspection_2task.csv.")
}


# ------------read data---------------
# Use the same trial selection, recoding and individual fits as analysis.R.
data_power_trials <- read_csv(
  trial_file,
  col_types = cols(participant = col_character()),
  show_col_types = FALSE
)


# ------------plot theme--------------
my_plot_theme <- theme(
  axis.title.x = element_text(
    color = "black",
    size = 14,
    face = "bold",
    margin = margin(t = 10)
  ),
  axis.title.y = element_text(
    color = "black",
    size = 14,
    face = "bold",
    margin = margin(r = 10)
  ),
  panel.border = element_blank(),
  panel.grid.major = element_blank(),
  panel.grid.minor = element_blank(),
  panel.background = element_blank(),
  axis.line = element_line(colour = "grey"),
  axis.text.x = element_text(size = 12, face = "bold", color = "black"),
  axis.text.y = element_text(size = 12, face = "bold", color = "black"),
  legend.title = element_text(size = 12, face = "bold"),
  legend.text = element_text(size = 10),
  strip.text.x = element_text(size = 12, face = "bold"),
  panel.spacing = unit(1.2, "lines")
)


# ------------helper: 2AFC error-rate psychometric function (logistic MLE)---------------
# Increasing logistic function for error rate vs. noise level:
#   psi_err(x) = lambda + (chance_err - lambda) / (1 + exp(-beta * (x - alpha)))
#   lambda     = lower asymptote (baseline error / lapse rate)
#   chance_err = 0.5 (fixed 2AFC chance error rate)
#   alpha      = midpoint noise level
#   beta       = slope steepness (> 0 means error increases with noise)
psychometric_error_logistic <- function(x, alpha, beta, lambda, chance_err = 0.5) {
  lambda + (chance_err - lambda) / (1 + exp(-beta * (x - alpha)))
}


fit_psychometric_error_pp <- function(df_pp, chance_err = 0.5) {
  df_counts <- df_pp %>%
    group_by(noiseLevel) %>%
    summarise(
      k_err = sum(idError == 1),
      n = n(),
      .groups = "drop"
    )

  neg_log_lik <- function(par) {
    alpha <- par[1]
    beta <- par[2]
    lambda <- par[3]
    p <- psychometric_error_logistic(
      df_counts$noiseLevel,
      alpha,
      beta,
      lambda,
      chance_err
    )
    p <- pmin(pmax(p, 1e-9), 1 - 1e-9)
    -sum(dbinom(df_counts$k_err, size = df_counts$n, prob = p, log = TRUE))
  }

  fit <- optim(
    par = c(alpha = 0.25, beta = 15, lambda = 0.05),
    fn = neg_log_lik,
    method = "L-BFGS-B",
    lower = c(alpha = -0.20, beta = 0.1, lambda = 0.00),
    upper = c(alpha = 1.00, beta = 100, lambda = 0.30)
  )

  alpha_hat <- unname(fit$par["alpha"])
  beta_hat <- unname(fit$par["beta"])
  lambda_hat <- unname(fit$par["lambda"])

  # Noise level at which predicted error rate = 0.25 (75% accuracy)
  threshold_25 <- if (lambda_hat < 0.25) {
    alpha_hat - (1 / beta_hat) * log((chance_err - lambda_hat) / (0.25 - lambda_hat) - 1)
  } else {
    NA_real_
  }

  data.frame(
    alpha = alpha_hat,
    beta = beta_hat,
    lambda = lambda_hat,
    threshold_25 = threshold_25,
    logLik = -fit$value,
    converged = fit$convergence == 0,
    stringsAsFactors = FALSE
  )
}


# ------------Part 1: arrange identification data---------------
data_power_part1 <- data_power_trials %>%
  filter(
    part == 1,
    !is.na(idCorr)
  ) %>%
  mutate(
    SubID = as.character(participant),
    noiseLevel = round(noiseLevel, 2),
    idError = 1L - as.integer(idCorr)
  )


# ------------Part 1: fit psychometric function per participant---------------
data_power_id_params <- data_power_part1 %>%
  group_by(SubID) %>%
  group_modify(~ fit_psychometric_error_pp(.x, chance_err = 0.5)) %>%
  ungroup()


# ------------Part 2: prepare introspection data---------------
# Keep Part 2 trials with valid Yes/No responses.
# introNo = 1 ("No", would NOT have identified it), 0 ("Yes", would have).
data_power_part2 <- data_power_trials %>%
  filter(
    part == 2,
    !is.na(introYes)
  ) %>%
  mutate(
    SubID = as.character(participant),
    noiseLevel = round(noiseLevel, 2),
    introNo = 1L - as.integer(introYes)
  )


# ------------Part 2: simulate a guess only after a reported "No"---------------
# Preserve introYes, introNo and introKey. Draw once per original No trial.
# All summaries and fits below use the same draws.
data_power_part2_guessed <- data_power_part2 %>%
  arrange(SubID, trialInPart) %>%
  mutate(
    was_guessed = introNo == 1L,
    guessedYes = withr::with_seed(
      part2_guess_seed,
      replace(
        as.integer(introYes),
        was_guessed,
        rbinom(
          n = sum(was_guessed),
          size = 1,
          prob = 0.5
        )
      )
    ),
    guessedNo = 1L - guessedYes,
    guessed_response = if_else(guessedYes == 1L, "Yes", "No")
  )

stopifnot(
  nrow(data_power_part2_guessed) == nrow(data_power_part2),
  all(data_power_part2_guessed$guessedYes[data_power_part2_guessed$introYes == 1L] == 1L),
  all(data_power_part2_guessed$guessedYes %in% 0:1)
)


# ------------helper: Part 2 psychometric function for recoded "No" rates---------------
# In expectation, P(recoded No) = 0.5 * P(reported No).
# T75 is the noise level at 75% recoded Yes (25% recoded No).
# Use Part 1's logistic curve and bounds, with several starting slopes.
fit_power_part2_guessed <- function(counts) {
  neg_log_lik <- function(par) {
    alpha <- par[1]
    beta <- exp(par[2])
    lambda <- par[3]

    p <- psychometric_error_logistic(
      counts$noiseLevel,
      alpha = alpha,
      beta = beta,
      lambda = lambda,
      chance_err = 0.5
    )

    p <- pmax(p, 1e-9)

    -sum(dbinom(counts$n_no, size = counts$n_trials, prob = p, log = TRUE))
  }

  fits <- lapply(c(5, 15, 50), function(slope) {
    nlminb(
      start = c(alpha = 0.30, log_beta = log(slope), lambda = 0.02),
      objective = neg_log_lik,
      lower = c(-0.20, log(0.1), 0),
      upper = c(1.00, log(100), 0.30)
    )
  })

  # Select the best converged fit across the three starting slopes.
  ok <- vapply(
    fits,
    function(fit) fit$convergence == 0,
    logical(1)
  )

  if (any(ok)) {
    fits <- fits[ok]
  }

  objectives <- vapply(
    fits,
    function(fit) fit$objective,
    numeric(1)
  )

  best <- fits[[which.min(objectives)]]

  alpha_hat <- best$par[[1]]
  beta_hat <- exp(best$par[[2]])
  lambda_hat <- best$par[[3]]

  # Noise level at which the predicted recoded "No" rate is 25%
  threshold_25 <- if (lambda_hat < 0.25) {
    alpha_hat + qlogis((0.25 - lambda_hat) / (0.5 - lambda_hat)) / beta_hat
  } else {
    NA_real_
  }

  tibble(
    alpha = alpha_hat,
    beta = beta_hat,
    lambda = lambda_hat,
    threshold_25 = threshold_25,
    logLik = -best$objective,
    converged = best$convergence == 0
  )
}


# ------------Part 2: arrange individual recoded "No" rates---------------
data_power_guessed_by_pp <- data_power_part2_guessed %>%
  group_by(SubID, noiseLevel) %>%
  summarise(
    n_trials = n(),
    original_yes = sum(introYes),
    original_no = sum(introNo),
    no_to_yes = sum(was_guessed & guessedYes == 1L),
    no_to_no = sum(was_guessed & guessedNo == 1L),
    n_yes = sum(guessedYes),
    n_no = sum(guessedNo),
    yes_rate = n_yes / n_trials,
    no_rate = n_no / n_trials,
    .groups = "drop"
  )


# ------------Part 2: fit recoded responses per participant---------------
data_power_intro_params <- data_power_guessed_by_pp %>%
  group_by(SubID) %>%
  group_modify(~ fit_power_part2_guessed(.x)) %>%
  ungroup()


# ------------arrange individual T75 differences for the power analysis---------------
# Fit the psychometric curves in noise units. Log each participant's two
# positive thresholds only after fitting. The paired difference on the log
# scale is log(adjusted introspection T75 / identification T75).
noise_limits <- range(data_power_part1$noiseLevel, na.rm = TRUE)

data_power_pairs <- data_power_id_params %>%
  select(
    SubID,
    identification_T75 = threshold_25,
    id_converged = converged,
    id_beta = beta
  ) %>%
  inner_join(
    data_power_intro_params %>%
      select(
        SubID,
        introspection_T75 = threshold_25,
        no_beta = beta,
        no_converged = converged,
        no_lambda = lambda
      ),
    by = "SubID"
  ) %>%
  left_join(
    data_power_guessed_by_pp %>%
      group_by(SubID) %>%
      summarise(
        brackets_25 = min(no_rate) <= 0.25 & max(no_rate) >= 0.25,
        .groups = "drop"
      ),
    by = "SubID"
  ) %>%
  mutate(
    T75_difference = introspection_T75 - identification_T75,
    review_fit = !id_converged |
      !no_converged |
      !brackets_25 |
      id_beta >= 99.999 |
      no_beta >= 99.999 |
      no_lambda >= 0.29999 |
      !between(identification_T75, noise_limits[1], noise_limits[2]) |
      !between(introspection_T75, noise_limits[1], noise_limits[2]) |
      !is.finite(T75_difference)
  )

stopifnot(
  !anyDuplicated(data_power_pairs$SubID),
  !anyNA(data_power_pairs$SubID)
)

data_power_converged <- data_power_pairs %>%
  filter(
    id_converged,
    no_converged,
    is.finite(identification_T75),
    is.finite(introspection_T75)
  )

# A zero or negative T75 has no finite logarithm. Report it before fitting.
data_power_nonpositive <- data_power_converged %>%
  filter(
    identification_T75 <= 0 | introspection_T75 <= 0
  )

if (nrow(data_power_nonpositive) > 0) {
  print(data_power_nonpositive, width = Inf)
  stop("Check nonpositive T75s before fitting the log model.")
}

data_power_converged <- data_power_converged %>%
  mutate(
    log_id_T75 = log(identification_T75),
    log_intro_T75 = log(introspection_T75),
    log_ratio = log_intro_T75 - log_id_T75
  )

data_power_unflagged <- data_power_converged %>%
  filter(
    !review_fit
  )


# ------------helper: fit log(threshold) with a participant random intercept---------------
fit_power_model <- function(df, sample_label) {
  stopifnot(
    nrow(df) >= 3,
    all(df$identification_T75 > 0),
    all(df$introspection_T75 > 0),
    sd(df$log_ratio) > 0
  )

  data_threshold_long <- df %>%
    select(
      SubID,
      identification_T75,
      introspection_T75
    ) %>%
    pivot_longer(
      cols = c(identification_T75, introspection_T75),
      names_to = "task",
      values_to = "threshold"
    ) %>%
    mutate(
      SubID = factor(SubID),
      task = factor(
        task,
        levels = c("identification_T75", "introspection_T75"),
        labels = c("Identification", "Introspection")
      )
    )

  model_threshold <- lmer(
    log(threshold) ~ task + (1 | SubID),
    data = data_threshold_long,
    REML = TRUE
  )

  threshold_means <- emmeans(
    model_threshold,
    ~ task,
    lmer.df = "satterthwaite"
  )

  log_contrast <- contrast(
    threshold_means,
    method = list(log_T75_ratio = c(-1, 1))
  ) %>%
    summary(
      infer = c(TRUE, TRUE),
      level = 0.95,
      type = "link"
    )

  # Exponentiate the contrast and its confidence limits to report the ratio
  # of geometric means. Cohen's d_z uses the paired log ratios.
  tibble(
    sample = sample_label,
    pilot_n = nrow(df),
    mean_log_id_T75 = mean(df$log_id_T75),
    mean_log_intro_T75 = mean(df$log_intro_T75),
    log_ratio = log_contrast$estimate,
    sd_log_ratio = sd(df$log_ratio),
    d_z = mean(df$log_ratio) / sd_log_ratio,
    T75_ratio = exp(log_ratio),
    ratio_lower95 = exp(log_contrast$lower.CL),
    ratio_upper95 = exp(log_contrast$upper.CL),
    sd_person = sqrt(as.numeric(VarCorr(model_threshold)$SubID)),
    sd_error = sigma(model_threshold),
    singular = isSingular(model_threshold),
    se = log_contrast$SE,
    df = log_contrast$df,
    p = log_contrast$p.value
  )
}


# ------------current effect size and pilot parameters---------------
pilot <- bind_rows(
  fit_power_model(data_power_converged, "Converged pairs"),
  fit_power_model(data_power_unflagged, "Unflagged pairs")
)

data_effect_size <- pilot %>%
  select(
    sample,
    pilot_n,
    log_ratio,
    sd_log_ratio,
    d_z,
    T75_ratio,
    ratio_lower95,
    ratio_upper95,
    p
  )

print(data_effect_size, width = Inf)


# ------------helper: refit the mixed model for simulated pairs---------------
# Each column represents one simulated study with two log thresholds per participant.
# The difference estimates the residual variance. The sum also contains
# between-participant variation. When its variance is smaller, REML sets
# the participant variance to zero and pools the two variance estimates.
refit_pairs <- function(log_id_t75, log_intro_t75) {
  n <- nrow(log_id_t75)

  column_variance <- function(x) {
    centered <- x - rep(colMeans(x), each = n)
    colSums(centered^2) / (n - 1)
  }

  variance_sum <- column_variance(log_intro_t75 + log_id_t75) / 2
  variance_difference <- column_variance(log_intro_t75 - log_id_t75) / 2
  boundary <- variance_sum <= variance_difference

  residual_variance <- ifelse(
    boundary,
    (variance_sum + variance_difference) / 2,
    variance_difference
  )

  list(
    log_ratio = colMeans(log_intro_t75 - log_id_t75),
    se = sqrt(2 * residual_variance / n),
    df = (n - 1) * (1 + boundary),
    singular = boundary
  )
}


# ------------check both variance cases against lmer and emmeans---------------
check_refit <- function(n, boundary) {
  x <- rnorm(n)
  y <- residuals(lm(rnorm(n) ~ x))
  weight <- if (boundary) -0.5 else 0.5

  data_check <- tibble(
    SubID = seq_len(n),
    log_id_T75 = log(0.25) + 0.25 * x,
    log_intro_T75 = log(0.32) + 0.25 * (y + weight * x),
    identification_T75 = exp(log_id_T75),
    introspection_T75 = exp(log_intro_T75),
    log_ratio = log_intro_T75 - log_id_T75
  )

  reference <- suppressMessages(fit_power_model(data_check, "Check"))

  simulated <- refit_pairs(
    as.matrix(data_check$log_id_T75),
    as.matrix(data_check$log_intro_T75)
  )

  p_value <- 2 * pt(-abs(simulated$log_ratio / simulated$se), simulated$df)

  stopifnot(
    reference$singular == boundary,
    simulated$singular == boundary,
    abs(reference$log_ratio - simulated$log_ratio) < 1e-7,
    abs(reference$se - simulated$se) < 1e-6,
    abs(reference$df - simulated$df) < 0.01,
    abs(reference$p - p_value) < 1e-5
  )
}

withr::with_seed(
  simulation_seed,
  {
    for (n in participant_n) {
      check_refit(n, FALSE)
      check_refit(n, TRUE)
    }
  }
)


# ------------helper: simulate the two log T75s for a future study---------------
# Draw the random intercept and both residuals on the fitted log scale.
# Scaling the log contrast by zero sets the threshold ratio to one.
simulate_power <- function(par, n, cell_seed) {
  assumed_log_ratio <- gap_scales * par$log_ratio
  detected <- integer(length(assumed_log_ratio))
  singular <- 0L

  withr::with_seed(
    cell_seed,
    {
      for (start in seq(1L, n_sim, by = 2500L)) {
        batch <- min(2500L, n_sim - start + 1L)

        draw <- function(sd) {
          matrix(
            rnorm(n * batch, sd = sd),
            nrow = n
          )
        }

        log_baseline <- par$mean_log_id_T75 + draw(par$sd_person)
        log_id_t75 <- log_baseline + draw(par$sd_error)
        log_intro_t75 <- log_baseline + draw(par$sd_error)

        fit <- refit_pairs(log_id_t75, log_intro_t75)

        stopifnot(
          all(is.finite(fit$log_ratio)),
          all(is.finite(fit$se)),
          all(fit$se > 0)
        )

        singular <- singular + sum(fit$singular)
        critical <- qt(1 - alpha / 2, df = fit$df) * fit$se

        # A constant shift in log T75 for Part 2 changes only the mean contrast.
        # Use the same random draws for all four assumed differences.
        for (i in seq_along(assumed_log_ratio)) {
          significant <- abs(fit$log_ratio + assumed_log_ratio[i]) > critical
          detected[i] <- detected[i] + sum(significant)
        }
      }
    }
  )

  # These intervals describe Monte Carlo uncertainty at a fixed pilot effect.
  ci <- vapply(
    detected,
    function(k) binom.test(k, n_sim)$conf.int,
    numeric(2)
  )

  tibble(
    sample = par$sample,
    pilot_n = par$pilot_n,
    n_participants = n,
    gap_scale = gap_scales,
    assumed_log_ratio = assumed_log_ratio,
    assumed_T75_ratio = exp(assumed_log_ratio),
    assumed_d_z = gap_scales * par$d_z,
    alpha = alpha,
    n_sim = n_sim,
    n_significant = detected,
    rejection_rate = detected / n_sim,
    lower95 = ci[1, ],
    upper95 = ci[2, ],
    mcse = sqrt(rejection_rate * (1 - rejection_rate) / n_sim),
    singular_rate = singular / n_sim,
    seed = cell_seed
  )
}


# ------------calculate power for different numbers of participants---------------
# The main analysis includes all converged pairs. Repeat with unflagged pairs.
results <- lapply(
  seq_len(nrow(pilot)),
  function(i) {
    message("Simulating ", pilot$sample[i], " ...")

    lapply(
      participant_n,
      function(n) {
        simulate_power(
          par = pilot[i, ],
          n = n,
          cell_seed = simulation_seed + 1000L * i + n
        )
      }
    ) %>%
      bind_rows()
  }
) %>%
  bind_rows()

power_summary <- results %>%
  filter(
    gap_scale > 0
  ) %>%
  rename(
    power = rejection_rate
  )

data_null_check <- results %>%
  filter(
    gap_scale == 0
  ) %>%
  rename(
    false_positive_rate = rejection_rate
  )


# ------------arrange power at the current effect size---------------
data_power_current <- power_summary %>%
  filter(
    sample == "Converged pairs",
    gap_scale == 1
  ) %>%
  arrange(n_participants)

data_power_targets <- tibble(
  target = c(0.80, 0.90, 0.95)
) %>%
  rowwise() %>%
  mutate(
    n_participants = first(data_power_current$n_participants[data_power_current$power >= target]),
    estimated_power = first(data_power_current$power[data_power_current$power >= target])
  ) %>%
  ungroup()


# ------------arrange current and smaller effects for the results table---------------
format_power <- function(x) {
  if_else(
    x > 0.99995 & x < 1,
    ">99.99%",
    sprintf("%.2f%%", 100 * x)
  )
}

data_power_table <- power_summary %>%
  filter(
    sample == "Converged pairs"
  ) %>%
  mutate(
    scenario = case_when(
      gap_scale == 1 ~ "Current",
      gap_scale == 0.75 ~ "75% of d",
      gap_scale == 0.50 ~ "50% of d"
    )
  ) %>%
  select(
    n_participants,
    scenario,
    power
  ) %>%
  pivot_wider(
    names_from = scenario,
    values_from = power
  ) %>%
  arrange(n_participants) %>%
  transmute(
    N = n_participants,
    `Log T75` = format_power(Current),
    `75% of d` = format_power(`75% of d`),
    `50% of d` = format_power(`50% of d`)
  )



# ------------display power and the first tested N reaching each target---------------
print(data_power_table, n = Inf, width = Inf)
print(data_power_targets, width = Inf)


# ------------arrange power curves for plotting---------------
power_labels <- sprintf(
  c("Log T75 d = %.3f", "75%% of d = %.3f", "50%% of d = %.3f"),
  pilot$d_z[1] * gap_scales[1:3]
)

data_power_plot <- power_summary %>%
  filter(
    sample == "Converged pairs"
  ) %>%
  mutate(
    scenario = factor(
      gap_scale,
      levels = c(1, 0.75, 0.50),
      labels = power_labels
    )
  )


# ------------plot 1: power for the paired log T75 difference---------------
my_plot_power <- ggplot() +
  geom_hline(
    yintercept = 0.80,
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_line(
    data = data_power_plot,
    aes(
      x = n_participants,
      y = power,
      color = scenario
    ),
    linewidth = 1.0
  ) +
  geom_errorbar(
    data = data_power_plot,
    aes(
      x = n_participants,
      ymin = lower95,
      ymax = upper95,
      color = scenario
    ),
    width = 0.5,
    linewidth = 0.5
  ) +
  geom_point(
    data = data_power_plot,
    aes(
      x = n_participants,
      y = power,
      color = scenario,
      shape = scenario
    ),
    size = 2.4
  ) +
  scale_color_manual(
    values = c("#7655AB", "#C45467", "#39817A"),
    name = NULL
  ) +
  scale_shape_manual(
    values = c(16, 17, 15),
    name = NULL
  ) +
  scale_x_continuous(
    breaks = seq(min(participant_n), max(participant_n), by = 5)
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2),
    labels = function(x) paste0(round(x * 100), "%")
  ) +
  labs(
    x = "Participants with Both T75s",
    y = "Estimated Power"
  ) +
  my_plot_theme +
  theme(
    legend.position = "top",
    legend.justification = "left",
    legend.text = element_text(size = 9),
    plot.caption = element_text(
      hjust = 0,
      size = 9,
      margin = margin(t = 10)
    )
  )


if (interactive() || dev.cur() != 1L) {
  print(my_plot_power)
}
