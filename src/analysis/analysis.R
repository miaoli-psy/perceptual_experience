# ------------library-----------------
library(dplyr)
library(readr)
library(ggplot2)
library(lme4)
library(emmeans)
library(sjPlot)
library(tidyverse)


# set working path
getwd()
# ------------set working path---------
setwd("D:/OneDrive/projects/perceptual_experience/src/analysis")


# ------------read data---------------
data <- read_csv(
  "../../data_preprocessed/data_introspection_2task.csv",
  col_types = cols(participant = col_character()),
  show_col_types = FALSE
)

# keep Part 1 (peripheral identification) trials with valid responses
data_part1 <- data %>%
  filter(
    part == 1,
    !is.na(idCorr)
  ) %>%
  mutate(
    SubID = as.character(participant),
    noiseLevel = round(noiseLevel, 2),
    idError = 1L - as.integer(idCorr)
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

# Report the fitted steepness beta, which is unchanged by display normalization.
fit_label <- function(criterion, threshold, beta, sep = "\n") {
  value <- ifelse(is.finite(threshold), sprintf("%.3f", threshold), "NA")
  paste0(criterion, " = ", value, sep, sprintf("Slope = %.2f", beta))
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


# ------------Part 1: arrange individual error-rate data---------------
data_err_by_pp <- data_part1 %>%
  group_by(SubID, noiseLevel) %>%
  summarise(
    n_trials = n(),
    n_errors = sum(idError == 1),
    error_rate = mean(idError),
    error_SE = sqrt(error_rate * (1 - error_rate) / n_trials),
    error_CI = 1.96 * error_SE,
    .groups = "drop"
  )


# ------------Part 1: fit psychometric function per participant---------------
data_psycho_params <- data_part1 %>%
  group_by(SubID) %>%
  group_modify(~ fit_psychometric_error_pp(.x, chance_err = 0.5)) %>%
  ungroup() %>%
  mutate(
    param_label = fit_label("T75", threshold_25, beta)
  )

print(data_psycho_params)


# Generate smooth fitted curves for plotting
noise_grid <- seq(
  min(data_part1$noiseLevel, na.rm = TRUE),
  max(data_part1$noiseLevel, na.rm = TRUE),
  length.out = 200
)

data_psycho_curves <- data_psycho_params %>%
  group_by(SubID) %>%
  reframe(
    noiseLevel = noise_grid,
    predicted_err = psychometric_error_logistic(
      noise_grid,
      alpha = alpha,
      beta = beta,
      lambda = lambda,
      chance_err = 0.5
    )
  )


# ------------plot 1: individual psychometric functions (low to high error)---------------
my_plot_psycho_error_by_pp <- ggplot() +
  geom_hline(
    yintercept = 0.5,
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_hline(
    yintercept = 0.25,
    linetype = "dotted",
    color = "#c3b5e8",
    alpha = 0.95
  ) +
  geom_vline(
    data = data_psycho_params %>% filter(!is.na(threshold_25)),
    aes(xintercept = threshold_25),
    linetype = "dotted",
    color = "#c3b5e8",
    alpha = 0.95
  ) +
  geom_line(
    data = data_psycho_curves,
    aes(x = noiseLevel, y = predicted_err),
    color = "#c3b5e8",
    linewidth = 1.0
  ) +
  geom_errorbar(
    data = data_err_by_pp,
    aes(
      x = noiseLevel,
      ymin = pmax(0, error_rate - error_CI),
      ymax = pmin(1, error_rate + error_CI)
    ),
    width = 0.0,
    linewidth = 0.5,
    color = "black",
    alpha = 0.6
  ) +
  geom_point(
    data = data_err_by_pp,
    aes(x = noiseLevel, y = error_rate),
    size = 3,
    color = "black",
    alpha = 0.6
  ) +
  geom_text(
    data = data_psycho_params,
    aes(x = 0.02, y = 0.72, label = param_label),
    hjust = 0,
    vjust = 1,
    size = 2.5,
    color = "black"
  ) +
  facet_wrap(~ SubID) +
  scale_x_continuous(
    breaks = seq(0, 0.6, by = 0.1)
  ) +
  scale_y_continuous(
    limits = c(0, 0.75),
    breaks = seq(0, 0.7, by = 0.1),
    labels = function(x) paste0(round(x * 100), "%")
  ) +
  labs(
    x = "Noise Level",
    y = "Error Rate (%)"
  ) +
  my_plot_theme


my_plot_psycho_error_by_pp


# ------------Part 1: arrange across-participant error-rate data---------------
# Average participant error rates first so each participant has equal weight.
# 95% CI is only computed when at least 2 participants are present.
data_err_across_pp <- data_err_by_pp %>%
  group_by(noiseLevel) %>%
  summarise(
    n = sum(!is.na(error_rate)),
    error_rate_sd = sd(error_rate, na.rm = TRUE),
    error_rate_mean = mean(error_rate, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    error_rate_SEM = if_else(n > 1, error_rate_sd / sqrt(n), NA_real_),
    error_rate_CI = if_else(
      n > 1,
      error_rate_SEM * qt(0.975, pmax(n - 1, 1)),
      NA_real_
    )
  )


# ------------Part 1: across-participant psychometric fit (visualization only)---------------
# Pooled fit across all trials for smooth visualization; use participant-level
# parameters (data_psycho_params) for group-level inference.
data_psycho_params_across_pp <- fit_psychometric_error_pp(
  data_part1,
  chance_err = 0.5
) %>%
  mutate(
    n_participants = n_distinct(data_part1$SubID),
    param_label = fit_label("T75", threshold_25, beta)
  )

print(data_psycho_params_across_pp)

data_psycho_curve_across_pp <- data.frame(
  noiseLevel = noise_grid,
  predicted_err = psychometric_error_logistic(
    noise_grid,
    alpha = data_psycho_params_across_pp$alpha,
    beta = data_psycho_params_across_pp$beta,
    lambda = data_psycho_params_across_pp$lambda,
    chance_err = 0.5
  )
)


# ------------plot 2: across-participant psychometric function---------------
my_plot_psycho_error_across_pp <- ggplot() +
  geom_hline(
    yintercept = 0.5,
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_hline(
    yintercept = 0.25,
    linetype = "dotted",
    color = "#c3b5e8",
    alpha = 0.95
  ) +
  geom_vline(
    data = data_psycho_params_across_pp %>% filter(!is.na(threshold_25)),
    aes(xintercept = threshold_25),
    linetype = "dotted",
    color = "#c3b5e8",
    alpha = 0.95
  ) +
  geom_point(
    data = data_err_by_pp,
    aes(x = noiseLevel, y = error_rate),
    position = position_jitter(width = 0.012, height = 0, seed = 20261213),
    size = 1.8,
    alpha = 0.35,
    color = "#707070"
  ) +
  geom_line(
    data = data_psycho_curve_across_pp,
    aes(x = noiseLevel, y = predicted_err),
    color = "#c3b5e8",
    linewidth = 1.1
  ) +
  geom_errorbar(
    data = data_err_across_pp,
    aes(
      x = noiseLevel,
      ymin = pmax(0, error_rate_mean - error_rate_CI),
      ymax = pmin(1, error_rate_mean + error_rate_CI)
    ),
    width = 0.0,
    linewidth = 0.6,
    color = "black",
    na.rm = TRUE
  ) +
  geom_point(
    data = data_err_across_pp,
    aes(x = noiseLevel, y = error_rate_mean),
    size = 3.2,
    color = "black",
    alpha = 0.6
  ) +
  geom_text(
    data = data_psycho_params_across_pp,
    aes(x = 0.02, y = 0.72, label = param_label),
    hjust = 0,
    vjust = 1,
    size = 3.8,
    color = "black",
    alpha = 1
  ) +
  scale_x_continuous(
    breaks = seq(0, 0.6, by = 0.1)
  ) +
  scale_y_continuous(
    limits = c(0, 0.75),
    breaks = seq(0, 0.7, by = 0.1),
    labels = function(x) paste0(round(x * 100), "%")
  ) +
  labs(
    x = "Noise Level",
    y = "Error Rate (%)"
  ) +
  my_plot_theme


my_plot_psycho_error_across_pp


# ------------Part 2: prepare introspection data---------------
# Keep Part 2 trials with valid Yes/No responses.
# introNo = 1 ("No", would NOT have identified it), 0 ("Yes", would have).
data_part2 <- data %>%
  filter(
    part == 2,
    !is.na(introYes)
  ) %>%
  mutate(
    SubID = as.character(participant),
    noiseLevel = round(noiseLevel, 2),
    introNo = 1L - as.integer(introYes)
  )


# ------------helper: Part 2 psychometric function (No rate vs. noise)---------------
# Increasing logistic function for P("No") vs. noise level:
#   psi_no(x) = gamma + (1 - gamma - lambda) / (1 + exp(-beta * (x - alpha)))
#   gamma     = lower asymptote (baseline "No" rate at low noise)
#   lambda    = upper lapse rate (upper asymptote = 1 - lambda)
#   alpha     = midpoint noise level
#   beta      = slope steepness (> 0 means "No" rate increases with noise)
psychometric_no_logistic <- function(x, alpha, beta, gamma, lambda) {
  gamma + (1 - gamma - lambda) / (1 + exp(-beta * (x - alpha)))
}

fit_psychometric_no_pp <- function(df_pp) {
  df_counts <- df_pp %>%
    group_by(noiseLevel) %>%
    summarise(
      k_no = sum(introNo == 1),
      n = n(),
      .groups = "drop"
    )
  
  neg_log_lik <- function(par) {
    alpha <- par[1]
    beta <- par[2]
    gamma <- par[3]
    lambda <- par[4]
    p <- psychometric_no_logistic(
      df_counts$noiseLevel,
      alpha,
      beta,
      gamma,
      lambda
    )
    p <- pmin(pmax(p, 1e-9), 1 - 1e-9)
    -sum(dbinom(df_counts$k_no, size = df_counts$n, prob = p, log = TRUE))
  }
  
  fit <- optim(
    par = c(alpha = 0.35, beta = 12, gamma = 0.05, lambda = 0.05),
    fn = neg_log_lik,
    method = "L-BFGS-B",
    lower = c(alpha = -0.20, beta = 0.1, gamma = 0.00, lambda = 0.00),
    upper = c(alpha = 1.00, beta = 100, gamma = 0.30, lambda = 0.30)
  )
  
  alpha_hat <- unname(fit$par["alpha"])
  beta_hat <- unname(fit$par["beta"])
  gamma_hat <- unname(fit$par["gamma"])
  lambda_hat <- unname(fit$par["lambda"])
  
  # Noise level at which predicted "No" rate = 0.50 (PSE)
  threshold_50 <- if (gamma_hat < 0.5 && (1 - lambda_hat) > 0.5) {
    alpha_hat - (1 / beta_hat) * log((1 - gamma_hat - lambda_hat) / (0.5 - gamma_hat) - 1)
  } else {
    NA_real_
  }
  
  data.frame(
    alpha = alpha_hat,
    beta = beta_hat,
    gamma = gamma_hat,
    lambda = lambda_hat,
    threshold_50 = threshold_50,
    logLik = -fit$value,
    converged = fit$convergence == 0,
    stringsAsFactors = FALSE
  )
}


# ------------Part 2: arrange individual "No" rate data---------------
data_no_by_pp <- data_part2 %>%
  group_by(SubID, noiseLevel) %>%
  summarise(
    n_trials = n(),
    n_no = sum(introNo == 1),
    no_rate = mean(introNo),
    no_SE = sqrt(no_rate * (1 - no_rate) / n_trials),
    no_CI = 1.96 * no_SE,
    .groups = "drop"
  )


# ------------Part 2: fit psychometric function per participant---------------
data_psycho_no_params <- data_part2 %>%
  group_by(SubID) %>%
  group_modify(~ fit_psychometric_no_pp(.x)) %>%
  ungroup() %>%
  mutate(
    param_label = fit_label("PSE", threshold_50, beta)
  )

print(data_psycho_no_params)


data_psycho_no_curves <- data_psycho_no_params %>%
  group_by(SubID) %>%
  reframe(
    noiseLevel = noise_grid,
    predicted_no = psychometric_no_logistic(
      noise_grid,
      alpha = alpha,
      beta = beta,
      gamma = gamma,
      lambda = lambda
    )
  )


# ------------plot 3: individual Part 2 psychometric functions---------------
my_plot_psycho_no_by_pp <- ggplot() +
  geom_hline(
    yintercept = 0.5,
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_vline(
    data = data_psycho_no_params %>% filter(!is.na(threshold_50)),
    aes(xintercept = threshold_50),
    linetype = "dotted",
    color = "#e6a0a9",
    alpha = 0.9
  ) +
  geom_line(
    data = data_psycho_no_curves,
    aes(x = noiseLevel, y = predicted_no),
    color = "#e6a0a9",
    linewidth = 1.0
  ) +
  geom_errorbar(
    data = data_no_by_pp,
    aes(
      x = noiseLevel,
      ymin = pmax(0, no_rate - no_CI),
      ymax = pmin(1, no_rate + no_CI)
    ),
    width = 0.0,
    linewidth = 0.5,
    color = "black",
    alpha = 0.6
  ) +
  geom_point(
    data = data_no_by_pp,
    aes(x = noiseLevel, y = no_rate),
    size = 3,
    color = "black",
    alpha = 0.6
  ) +
  geom_text(
    data = data_psycho_no_params,
    aes(x = 0.02, y = 0.98, label = param_label),
    hjust = 0,
    vjust = 1,
    size = 2.5,
    color = "black"
  ) +
  facet_wrap(~ SubID) +
  scale_x_continuous(
    breaks = seq(0, 0.6, by = 0.1)
  ) +
  scale_y_continuous(
    limits = c(0, 1.02),
    breaks = seq(0, 1.0, by = 0.2),
    labels = function(x) paste0(round(x * 100), "%")
  ) +
  labs(
    x = "Noise Level",
    y = "Introspective 'No' Responses (%)"
  ) +
  my_plot_theme


my_plot_psycho_no_by_pp


# ------------Part 2: arrange across-participant "No" rate data---------------
data_no_across_pp <- data_no_by_pp %>%
  group_by(noiseLevel) %>%
  summarise(
    n = sum(!is.na(no_rate)),
    no_rate_sd = sd(no_rate, na.rm = TRUE),
    no_rate_mean = mean(no_rate, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    no_rate_SEM = if_else(n > 1, no_rate_sd / sqrt(n), NA_real_),
    no_rate_CI = if_else(
      n > 1,
      no_rate_SEM * qt(0.975, pmax(n - 1, 1)),
      NA_real_
    )
  )


# ------------Part 2: across-participant psychometric fit (visualization only)---------------
data_psycho_no_params_across_pp <- fit_psychometric_no_pp(data_part2) %>%
  mutate(
    n_participants = n_distinct(data_part2$SubID),
    param_label = fit_label("PSE", threshold_50, beta)
  )

print(data_psycho_no_params_across_pp)

data_psycho_no_curve_across_pp <- data.frame(
  noiseLevel = noise_grid,
  predicted_no = psychometric_no_logistic(
    noise_grid,
    alpha = data_psycho_no_params_across_pp$alpha,
    beta = data_psycho_no_params_across_pp$beta,
    gamma = data_psycho_no_params_across_pp$gamma,
    lambda = data_psycho_no_params_across_pp$lambda
  )
)


# ------------plot 4: across-participant Part 2 psychometric function---------------
my_plot_psycho_no_across_pp <- ggplot() +
  geom_hline(
    yintercept = 0.5,
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_vline(
    data = data_psycho_no_params_across_pp %>% filter(!is.na(threshold_50)),
    aes(xintercept = threshold_50),
    linetype = "dotted",
    color = "#e6a0a9",
    alpha = 0.9
  ) +
  geom_point(
    data = data_no_by_pp,
    aes(x = noiseLevel, y = no_rate),
    position = position_jitter(width = 0.012, height = 0, seed = 20261213),
    size = 1.8,
    alpha = 0.35,
    color = "#707070"
  ) +
  geom_line(
    data = data_psycho_no_curve_across_pp,
    aes(x = noiseLevel, y = predicted_no),
    color = "#e6a0a9",
    linewidth = 1.1
  ) +
  geom_errorbar(
    data = data_no_across_pp,
    aes(
      x = noiseLevel,
      ymin = pmax(0, no_rate_mean - no_rate_CI),
      ymax = pmin(1, no_rate_mean + no_rate_CI)
    ),
    width = 0.0,
    linewidth = 0.6,
    color = "black",
    na.rm = TRUE,
    alpha = 0.6
  ) +
  geom_point(
    data = data_no_across_pp,
    aes(x = noiseLevel, y = no_rate_mean),
    size = 3.2,
    color = "black",
    alpha = 0.6
  ) +
  geom_text(
    data = data_psycho_no_params_across_pp,
    aes(x = 0.02, y = 0.98, label = param_label),
    hjust = 0,
    vjust = 1,
    size = 3.5,
    color = "black",
  ) +
  scale_x_continuous(
    breaks = seq(0, 0.6, by = 0.1)
  ) +
  scale_y_continuous(
    limits = c(0, 1.02),
    breaks = seq(0, 1.0, by = 0.2),
    labels = function(x) paste0(round(x * 100), "%")
  ) +
  labs(
    x = "Noise Level",
    y = "Introspective 'No' Responses (%)"
  ) +
  my_plot_theme


my_plot_psycho_no_across_pp


# ------------Part 2: simulate a guess only after a reported "No"---------------
# Preserve introYes, introNo and introKey. Draw once per original No trial.
# All summaries and fits below use the same draws.
part2_guess_seed <- 42

data_part2_guessed <- data_part2 %>%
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
  nrow(data_part2_guessed) == nrow(data_part2),
  all(data_part2_guessed$guessedYes[data_part2_guessed$introYes == 1L] == 1L),
  all(data_part2_guessed$guessedYes %in% 0:1)
)


# ------------helper: Part 2 psychometric function for recoded "No" rates---------------
# In expectation, P(recoded No) = 0.5 * P(reported No).
# T75 is the noise level at 75% recoded Yes (25% recoded No).
# Use Part 1's logistic curve and bounds, with several starting slopes.
fit_part2_guessed <- function(counts) {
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
    converged = best$convergence == 0,
    param_label = fit_label("T75", threshold_25, beta)
  )
}


# ------------Part 2: arrange individual recoded "No" rates---------------
data_guessed_by_pp <- data_part2_guessed %>%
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


# ------------adjusted Part 2: arrange individual confidence intervals---------------
data_guessed_ci_by_pp <- data_guessed_by_pp %>%
  mutate(
    no_SE = sqrt(no_rate * (1 - no_rate) / n_trials),
    no_CI = 1.96 * no_SE
  )


# ------------Part 2: fit recoded responses per participant---------------
params_guessed_by_pp <- data_guessed_by_pp %>%
  group_by(SubID) %>%
  group_modify(~ fit_part2_guessed(.x)) %>%
  ungroup()

print(params_guessed_by_pp)


# Generate smooth fitted curves for plotting
curves_guessed_by_pp <- params_guessed_by_pp %>%
  group_by(SubID) %>%
  reframe(
    noiseLevel = noise_grid,
    predicted_no = psychometric_error_logistic(
      noise_grid,
      alpha = alpha,
      beta = beta,
      lambda = lambda,
      chance_err = 0.5
    ),
    predicted_yes = 1 - predicted_no
  )


# ------------plot 5: individual Part 2 psychometric functions after recoding---------------
my_plot_guessed_by_pp <- ggplot() +
  geom_hline(
    yintercept = 0.25,
    linetype = "dashed",
    color = "grey60"
  ) +
  geom_vline(
    data = params_guessed_by_pp,
    aes(xintercept = threshold_25),
    linetype = "dotted",
    color = "#e6a0a9",
    na.rm = TRUE
  ) +
  geom_line(
    data = curves_guessed_by_pp,
    aes(x = noiseLevel, y = predicted_no),
    color = "#e6a0a9",
    linewidth = 1.1
  ) +
  geom_errorbar(
    data = data_guessed_ci_by_pp,
    aes(
      x = noiseLevel,
      ymin = pmax(0, no_rate - no_CI),
      ymax = pmin(1, no_rate + no_CI)
    ),
    width = 0.0,
    linewidth = 0.5,
    color = "black",
    alpha = 0.6
  ) +
  geom_point(
    data = data_guessed_by_pp,
    aes(x = noiseLevel, y = no_rate),
    size = 2.4
  ) +
  geom_text(
    data = params_guessed_by_pp,
    aes(x = 0, y = Inf, label = param_label),
    hjust = 0,
    vjust = 1.2,
    size = 2.7
  ) +
  facet_wrap(
    ~ SubID,
    ncol = 4
  ) +
  scale_x_continuous(
    breaks = seq(0, 0.6, by = 0.1)
  ) +
  expand_limits(y = c(0, 0.6)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.1),
    labels = scales::label_percent(accuracy = 1)
  ) +
  labs(
    x = "Noise Level",
    y = "Introspection performance",
    caption = "Yes responses were retained. Each No was randomly recoded as Yes or No (50/50). Error bars show 95% CIs."
  ) +
  my_plot_theme +
  theme(
    axis.text = element_text(size = 9)
  )


my_plot_guessed_by_pp


# ------------Part 2: arrange pooled recoded "No" rates---------------
data_guessed_pooled <- data_part2_guessed %>%
  group_by(noiseLevel) %>%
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

print(data_guessed_pooled)


# ------------adjusted Part 2: arrange across-participant "No" rates---------------
# Give each participant equal weight, as in Part 1.
data_guessed_across_pp <- data_guessed_by_pp %>%
  group_by(noiseLevel) %>%
  summarise(
    n = sum(!is.na(no_rate)),
    no_rate_sd = sd(no_rate, na.rm = TRUE),
    no_rate_mean = mean(no_rate, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    no_rate_SEM = if_else(n > 1, no_rate_sd / sqrt(n), NA_real_),
    no_rate_CI = if_else(
      n > 1,
      no_rate_SEM * qt(0.975, pmax(n - 1, 1)),
      NA_real_
    )
  )


# ------------Part 2: pooled psychometric fit for recoded responses---------------
params_guessed_pooled <- fit_part2_guessed(data_guessed_pooled)

print(params_guessed_pooled)


# Generate smooth fitted curves for plotting
curves_guessed_pooled <- params_guessed_pooled %>%
  reframe(
    noiseLevel = noise_grid,
    predicted_no = psychometric_error_logistic(
      noise_grid,
      alpha = alpha,
      beta = beta,
      lambda = lambda,
      chance_err = 0.5
    ),
    predicted_yes = 1 - predicted_no
  )


# ------------plot 6: pooled Part 2 psychometric function after recoding---------------
my_plot_guessed_pooled <- ggplot() +
  geom_hline(
    yintercept = 0.25,
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_vline(
    data = params_guessed_pooled,
    aes(xintercept = threshold_25),
    linetype = "dotted",
    color = "grey50",
    na.rm = TRUE
  ) +
  geom_point(
    data = data_guessed_by_pp,
    aes(x = noiseLevel, y = no_rate),
    position = position_jitter(width = 0.012, height = 0, seed = 20261213),
    size = 1.8,
    alpha = 0.35,
    color = "#707070"
  ) +
  geom_line(
    data = curves_guessed_pooled,
    aes(x = noiseLevel, y = predicted_no),
    color = "#e6a0a9",
    linewidth = 1.1
  ) +
  geom_errorbar(
    data = data_guessed_across_pp,
    aes(
      x = noiseLevel,
      ymin = pmax(0, no_rate_mean - no_rate_CI),
      ymax = pmin(1, no_rate_mean + no_rate_CI)
    ),
    width = 0.0,
    linewidth = 0.6,
    color = "black",
    na.rm = TRUE,
    alpha = 0.6
  ) +
  geom_point(
    data = data_guessed_across_pp,
    aes(x = noiseLevel, y = no_rate_mean),
    size = 2.4
  ) +
  geom_text(
    data = params_guessed_pooled,
    aes(x = 0, y = Inf, label = param_label),
    hjust = 0,
    vjust = 1.2,
    size = 3.8
  ) +
  scale_x_continuous(
    breaks = seq(0, 0.6, by = 0.1)
  ) +
  expand_limits(y = c(0, 0.6)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.1),
    labels = scales::label_percent(accuracy = 1)
  ) +
  labs(
    x = "Noise Level",
    y = "Introspection performance",
    caption = "Yes responses were retained. Each No was randomly recoded as Yes or No (50/50). Error bars show 95% CIs."
  ) +
  my_plot_theme


my_plot_guessed_pooled


# # ------------Part 2: save recoded trials, counts, fits and plots separately---------------
guess_dir <- "../../results/part2_guessed"
# 
# dir.create(
#   guess_dir,
#   recursive = TRUE,
#   showWarnings = FALSE
# )
# 
# data_part2_guessed %>%
#   select(
#     SubID,
#     trialInPart,
#     noiseLevel,
#     trialType,
#     introYes,
#     introNo,
#     was_guessed,
#     guessed_response,
#     guessedYes,
#     guessedNo
#   ) %>%
#   write_csv(
#     file.path(guess_dir, "trials.csv")
#   )
# 
# write_csv(
#   data_guessed_by_pp,
#   file.path(guess_dir, "counts_by_pp.csv")
# )
# 
# write_csv(
#   data_guessed_pooled,
#   file.path(guess_dir, "counts_pooled.csv")
# )
# 
# write_csv(
#   select(params_guessed_by_pp, -param_label),
#   file.path(guess_dir, "fits_by_pp.csv")
# )
# 
# write_csv(
#   select(params_guessed_pooled, -param_label),
#   file.path(guess_dir, "fit_pooled.csv")
# )
# 
# ggsave(
#   filename = file.path(guess_dir, "curves_by_pp.png"),
#   plot = my_plot_guessed_by_pp,
#   width = 13,
#   height = 16,
#   dpi = 150,
#   bg = "white",
#   type = "cairo"
# )
# 
# ggsave(
#   filename = file.path(guess_dir, "curve_pooled.png"),
#   plot = my_plot_guessed_pooled,
#   width = 8,
#   height = 5.5,
#   dpi = 150,
#   bg = "white",
#   type = "cairo"
# )


# ------------Part 1 & adjusted Part 2: compare the two psychometric fits---------------
# Both curves approach 50%. Plot the error and recoded "No" rates directly.
# T75 corresponds to 25% errors in Part 1 and 25% recoded "No" in Part 2.
# Reuse the same recoded trials and fits as in plots 5 and 6.

overlay_id <- data_psycho_params_across_pp
overlay_no <- params_guessed_pooled

overlay_id_t75 <- overlay_id$threshold_25
overlay_no_t75 <- overlay_no$threshold_25

id_error_at <- function(x) {
  psychometric_error_logistic(
    x,
    alpha = overlay_id$alpha,
    beta = overlay_id$beta,
    lambda = overlay_id$lambda,
    chance_err = 0.5
  )
}

intro_no_at <- function(x) {
  psychometric_error_logistic(
    x,
    alpha = overlay_no$alpha,
    beta = overlay_no$beta,
    lambda = overlay_no$lambda,
    chance_err = 0.5
  )
}

stopifnot(
  overlay_id$converged,
  overlay_no$converged,
  setequal(data_err_by_pp$SubID, data_guessed_by_pp$SubID),
  abs(id_error_at(overlay_id_t75) - 0.25) < 1e-8,
  abs(intro_no_at(overlay_no_t75) - 0.25) < 1e-8
)


# ------------arrange pooled overlay data---------------
data_overlay_summary <- tibble::tibble(
  participants = overlay_id$n_participants,
  identification_T75 = overlay_id_t75,
  introspection_T75 = overlay_no_t75,
  T75_difference = overlay_no_t75 - overlay_id_t75,
  accuracy_at_introspection_T75 = 1 - id_error_at(overlay_no_t75),
  recoded_yes_at_identification_T75 = 1 - intro_no_at(overlay_id_t75)
)

print(data_overlay_summary, width = Inf)


data_overlay_obs <- bind_rows(
  data_err_across_pp %>%
    transmute(
      noiseLevel,
      task = "Identification",
      y = error_rate_mean,
      ci = error_rate_CI
    ),
  data_guessed_across_pp %>%
    transmute(
      noiseLevel,
      task = "Introspection",
      y = no_rate_mean,
      ci = no_rate_CI
    )
)

overlay_grid <- sort(unique(c(noise_grid, overlay_id_t75, overlay_no_t75)))

data_overlay_lines <- bind_rows(
  tibble::tibble(
    noiseLevel = overlay_grid,
    task = "Identification",
    y = id_error_at(overlay_grid)
  ),
  tibble::tibble(
    noiseLevel = overlay_grid,
    task = "Introspection",
    y = intro_no_at(overlay_grid)
  )
)

data_overlay_marks <- tibble::tibble(
  task = c("Identification", "Introspection"),
  noiseLevel = c(overlay_id_t75, overlay_no_t75),
  y = 0.25
)


# ------------overlay plot settings---------------
overlay_cols <- c(
  "Identification" = "#c3b5e8",
  "Introspection" = "#e6a0a9"
)

overlay_shapes <- c(
  "Identification" = 16,
  "Introspection" = 17
)

overlay_linetypes <- c(
  "Identification" = "solid",
  "Introspection" = "longdash"
)

overlay_key <- c(
  "Identification" = "Identification (error rate)",
  "Introspection" = 'Adjusted introspection ("No" rate)'
)


# ------------arrange individual observations for plots 7 and 8---------------
data_overlay_pp_obs <- bind_rows(
  data_err_by_pp %>%
    transmute(
      SubID,
      noiseLevel,
      task = "Identification",
      y = error_rate,
      ymin = pmax(0, error_rate - error_CI),
      ymax = pmin(1, error_rate + error_CI)
    ),
  data_guessed_ci_by_pp %>%
    transmute(
      SubID,
      noiseLevel,
      task = "Introspection",
      y = no_rate,
      ymin = pmax(0, no_rate - no_CI),
      ymax = pmin(1, no_rate + no_CI)
    )
)


# ------------plot 7: pooled Part 1 and adjusted Part 2 fits---------------
my_plot_psycho_overlay <- ggplot() +
  geom_point(
    data = data_overlay_pp_obs,
    aes(x = noiseLevel, y = y, color = task, shape = task),
    position = position_jitter(width = 0.012, height = 0, seed = 20261213),
    size = 1.7,
    alpha = 0.45,
    show.legend = FALSE
  ) +
  geom_hline(
    yintercept = 0.25,
    color = "grey50",
    linetype = "dashed",
    linewidth = 0.55
  ) +
  geom_segment(
    data = data_overlay_marks,
    aes(
      x = noiseLevel,
      xend = noiseLevel,
      y = 0,
      yend = y,
      color = task
    ),
    linetype = "dotted",
    linewidth = 0.8,
    show.legend = FALSE
  ) +
  geom_errorbar(
    data = data_overlay_obs,
    aes(
      x = noiseLevel,
      ymin = y - ci,
      ymax = y + ci,
      color = task
    ),
    width = 0.0,
    alpha = 0.7,
    linewidth = 0.55,
    show.legend = FALSE,
    na.rm = TRUE
  ) +
  geom_line(
    data = data_overlay_lines,
    aes(
      x = noiseLevel,
      y = y,
      color = task,
      linetype = task
    ),
    linewidth = 1.15
  ) +
  geom_point(
    data = data_overlay_obs,
    aes(
      x = noiseLevel,
      y = y,
      color = task,
      shape = task
    ),
    size = 3.1
  ) +
  geom_point(
    data = data_overlay_marks,
    aes(
      x = noiseLevel,
      y = y,
      color = task
    ),
    shape = 21,
    size = 3.8,
    fill = "white",
    stroke = 1.2,
    show.legend = FALSE
  ) +
  annotate(
    "text",
    x = overlay_id_t75 - 0.025,
    y = 0.54,
    hjust = 1,
    fontface = "bold",
    label = overlay_id$param_label,
    color = overlay_cols[["Identification"]],
    size = 4
  ) +
  annotate(
    "text",
    x = overlay_no_t75 + 0.085,
    y = 0.10,
    hjust = 0,
    fontface = "bold",
    label = overlay_no$param_label,
    color = overlay_cols[["Introspection"]],
    size = 4
  ) +
  scale_color_manual(
    values = overlay_cols,
    labels = overlay_key,
    name = NULL
  ) +
  scale_shape_manual(
    values = overlay_shapes,
    labels = overlay_key,
    name = NULL
  ) +
  scale_linetype_manual(
    values = overlay_linetypes,
    labels = overlay_key,
    name = NULL
  ) +
  scale_x_continuous(
    breaks = seq(0, 0.6, by = 0.1),
    expand = expansion(mult = 0.02)
  ) +
  scale_y_continuous(
    breaks = sort(c(seq(0, 1, by = 0.1), 0.25)),
    labels = function(x) paste0(round(x * 100), "%"),
    expand = expansion(mult = c(0.015, 0.02))
  ) +
  expand_limits(y = c(0, 0.60)) +
  labs(
    x = "Noise Level",
    y = "Error or 'No' Rate (%)"
  ) +
  my_plot_theme +
  theme(
    legend.position = "top",
    legend.justification = "left",
    legend.key = element_blank(),
    legend.key.width = unit(1.3, "cm"),
    plot.caption = element_text(
      hjust = 0,
      size = 10,
      margin = margin(t = 10)
    )
  )


my_plot_psycho_overlay


# ------------arrange performance data for the pooled overlay---------------
# Part 1 performance is accuracy. Adjusted Part 2 performance is the recoded "Yes" rate.
# Keep the fitted curves and T75 values in noise units. Reverse the x-axis for display.
data_performance_by_pp <- data_overlay_pp_obs %>%
  transmute(
    SubID,
    noiseLevel,
    task,
    performance = 1 - y
  )

data_performance_across_pp <- data_overlay_obs %>%
  transmute(
    noiseLevel,
    task,
    performance = 1 - y,
    lower_CI = 1 - (y + ci),
    upper_CI = 1 - (y - ci)
  )

data_performance_curves <- data_overlay_lines %>%
  transmute(
    noiseLevel,
    task,
    performance = 1 - y
  )

data_performance_marks <- data_overlay_marks %>%
  transmute(
    noiseLevel,
    task,
    performance = 1 - y
  )

performance_key <- c(
  "Identification" = "Identification (accuracy)",
  "Introspection" = "Adjusted introspection ('Yes' rate)"
)


# ------------plot 7b: pooled performance by stimulus intensity---------------
my_plot_psycho_overlay_performance <- ggplot() +
  geom_point(
    data = data_performance_by_pp,
    aes(x = noiseLevel, y = performance, color = task, shape = task),
    position = position_jitter(width = 0.012, height = 0, seed = 20261213),
    size = 1.7,
    alpha = 0.45,
    show.legend = FALSE
  ) +
  geom_hline(
    yintercept = 0.75,
    color = "grey50",
    linetype = "dashed",
    linewidth = 0.55
  ) +
  geom_segment(
    data = data_performance_marks,
    aes(
      x = noiseLevel,
      xend = noiseLevel,
      y = -Inf,
      yend = performance,
      color = task
    ),
    linetype = "dotted",
    linewidth = 0.8,
    show.legend = FALSE
  ) +
  geom_errorbar(
    data = data_performance_across_pp,
    aes(
      x = noiseLevel,
      ymin = lower_CI,
      ymax = upper_CI,
      color = task
    ),
    width = 0.0,
    alpha = 0.7,
    linewidth = 0.55,
    show.legend = FALSE,
    na.rm = TRUE
  ) +
  geom_line(
    data = data_performance_curves,
    aes(
      x = noiseLevel,
      y = performance,
      color = task,
      linetype = task
    ),
    linewidth = 1.15
  ) +
  geom_point(
    data = data_performance_across_pp,
    aes(
      x = noiseLevel,
      y = performance,
      color = task,
      shape = task
    ),
    size = 3.1
  ) +
  geom_point(
    data = data_performance_marks,
    aes(
      x = noiseLevel,
      y = performance,
      color = task
    ),
    shape = 21,
    size = 3.8,
    fill = "white",
    stroke = 1.2,
    show.legend = FALSE
  ) +
  annotate(
    "text",
    x = overlay_id_t75 - 0.025,
    y = 0.46,
    hjust = 0,
    fontface = "bold",
    label = overlay_id$param_label,
    color = overlay_cols[["Identification"]],
    size = 4
  ) +
  annotate(
    "text",
    x = overlay_no_t75 + 0.085,
    y = 0.90,
    hjust = 1,
    fontface = "bold",
    label = overlay_no$param_label,
    color = overlay_cols[["Introspection"]],
    size = 4
  ) +
  scale_color_manual(
    values = overlay_cols,
    labels = performance_key,
    name = NULL
  ) +
  scale_shape_manual(
    values = overlay_shapes,
    labels = performance_key,
    name = NULL
  ) +
  scale_linetype_manual(
    values = overlay_linetypes,
    labels = performance_key,
    name = NULL
  ) +
  scale_x_reverse(
    breaks = seq(0.6, 0, by = -0.1),
    labels = c("0.6\nLow", "0.5", "0.4", "0.3", "0.2", "0.1", "0.0\nHigh"),
    expand = expansion(mult = 0.02)
  ) +
  scale_y_continuous(
    breaks = sort(c(seq(0, 1, by = 0.1), 0.75)),
    labels = function(x) paste0(round(x * 100), "%"),
    expand = expansion(mult = c(0.015, 0.02))
  ) +
  expand_limits(y = c(0.40, 1)) +
  labs(
    x = "Stimulus Intensity",
    y = "Performance (%)"
  ) +
  my_plot_theme +
  theme(
    legend.position = "top",
    legend.justification = "left",
    legend.key = element_blank(),
    legend.key.width = unit(1.3, "cm"),
    plot.caption = element_text(
      hjust = 0,
      size = 10,
      margin = margin(t = 10)
    )
  )


my_plot_psycho_overlay_performance


# ------------arrange individual overlay data---------------
# Keep observed rates and intervals above 50% visible.
data_overlay_by_pp <- data_psycho_params %>%
  select(
    SubID,
    identification_T75 = threshold_25,
    id_converged = converged,
    id_beta = beta
  ) %>%
  inner_join(
    params_guessed_by_pp %>%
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
    data_guessed_by_pp %>%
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
      !between(identification_T75, min(noise_grid), max(noise_grid)) |
      !between(introspection_T75, min(noise_grid), max(noise_grid)) |
      !is.finite(T75_difference)
  )

data_overlay_pp_lines <- bind_rows(
  data_psycho_curves %>%
    transmute(
      SubID,
      noiseLevel,
      task = "Identification",
      y = predicted_err
    ),
  curves_guessed_by_pp %>%
    transmute(
      SubID,
      noiseLevel,
      task = "Introspection",
      y = predicted_no
    )
)

data_overlay_pp_marks <- bind_rows(
  data_overlay_by_pp %>%
    transmute(
      SubID,
      task = "Identification",
      x = identification_T75
    ),
  data_overlay_by_pp %>%
    transmute(
      SubID,
      task = "Introspection",
      x = introspection_T75
    )
) %>%
  filter(
    between(x, min(noise_grid), max(noise_grid))
  )

overlay_pp_labels <- with(
  data_overlay_by_pp,
  setNames(
    paste(
      paste0(SubID, ifelse(review_fit, " *", "")),
      fit_label("ID T75", identification_T75, id_beta, sep = "   "),
      fit_label("Adj. T75", introspection_T75, no_beta, sep = "   "),
      sep = "\n"
    ),
    SubID
  )
)


# ------------plot 8: individual Part 1 and adjusted Part 2 fits---------------
my_plot_psycho_overlay_by_pp <- ggplot() +
  geom_hline(
    yintercept = 0.25,
    color = "grey50",
    linetype = "dashed",
    linewidth = 0.35
  ) +
  geom_segment(
    data = data_overlay_pp_marks,
    aes(
      x = x,
      xend = x,
      y = 0,
      yend = 0.25,
      color = task
    ),
    linetype = "dotted",
    show.legend = FALSE
  ) +
  geom_errorbar(
    data = data_overlay_pp_obs,
    aes(
      x = noiseLevel,
      ymin = ymin,
      ymax = ymax,
      color = task
    ),
    width = 0,
    linewidth = 0.4,
    alpha = 0.7,
    show.legend = FALSE
  ) +
  geom_line(
    data = data_overlay_pp_lines,
    aes(
      x = noiseLevel,
      y = y,
      color = task,
      linetype = task
    ),
    linewidth = 0.8
  ) +
  geom_point(
    data = data_overlay_pp_obs,
    aes(
      x = noiseLevel,
      y = y,
      color = task,
      shape = task
    ),
    size = 1.8
  ) +
  facet_wrap(
    ~ SubID,
    ncol = 4,
    labeller = as_labeller(overlay_pp_labels)
  ) +
  scale_color_manual(
    values = overlay_cols,
    labels = overlay_key,
    name = NULL
  ) +
  scale_shape_manual(
    values = overlay_shapes,
    labels = overlay_key,
    name = NULL
  ) +
  scale_linetype_manual(
    values = overlay_linetypes,
    labels = overlay_key,
    name = NULL
  ) +
  scale_x_continuous(
    breaks = seq(0, 0.6, by = 0.1),
    expand = expansion(mult = 0.02)
  ) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.25),
    labels = function(x) paste0(round(x * 100), "%")
  ) +
  labs(
    x = "Noise Level",
    y = "Error or Recoded 'No' Rate (%)",
    caption = "* Flagged for review due to convergence, a parameter bound or a threshold outside the observed range."
  ) +
  my_plot_theme +
  theme(
    legend.position = "top",
    legend.justification = "left",
    legend.key = element_blank(),
    legend.key.width = unit(1.3, "cm"),
    strip.text.x = element_text(size = 9, face = "bold", lineheight = 1.05),
    axis.text = element_text(size = 9, face = "bold"),
    plot.caption = element_text(
      hjust = 0,
      size = 9,
      margin = margin(t = 10)
    )
  )


my_plot_psycho_overlay_by_pp


# # ------------optional paired bootstrap: difference between the pooled T75s---------------
# # Resample participants with both tasks and all noise levels together.
# # Use the same recoded responses as the adjusted fit in plot 6.
# # The difference is adjusted introspection T75 minus identification T75.
#
# # ------------arrange participant x noise level counts---------------
# n_errors_pp <- xtabs(n_errors ~ SubID + noiseLevel, data = data_err_by_pp)
# n_trials_id_pp <- xtabs(n_trials ~ SubID + noiseLevel, data = data_err_by_pp)
# n_no_pp <- xtabs(n_no ~ SubID + noiseLevel, data = data_guessed_by_pp)
# n_trials_no_pp <- xtabs(n_trials ~ SubID + noiseLevel, data = data_guessed_by_pp)
#
# stopifnot(
#   identical(dimnames(n_errors_pp), dimnames(n_no_pp)),
#   all(n_trials_id_pp > 0),
#   all(n_trials_no_pp > 0)
# )
#
# noise_levels <- as.numeric(colnames(n_errors_pp))
# n_pp <- nrow(n_errors_pp)
#
#
# # ------------helper: refit pooled Part 1 T75 from counts---------------
# fit_identification_threshold <- function(k, n) {
#   start <- with(overlay_id, c(alpha, log(beta), lambda))
#   retry <- c(0.25, log(15), 0.05)
#   lower <- c(-0.20, log(0.1), 0)
#   upper <- c(1, log(100), 0.30)
#
#   neg_log_lik <- function(par) {
#     p <- psychometric_error_logistic(
#       noise_levels,
#       alpha = par[1],
#       beta = exp(par[2]),
#       lambda = par[3],
#       chance_err = 0.5
#     )
#     p <- pmin(pmax(p, 1e-9), 1 - 1e-9)
#     -sum(dbinom(k, size = n, prob = p, log = TRUE))
#   }
#
#   fit_counts <- function(initial) {
#     optim(
#       par = initial,
#       fn = neg_log_lik,
#       method = "L-BFGS-B",
#       lower = lower,
#       upper = upper,
#       control = list(
#         ndeps = rep(1e-6, length(initial)),
#         maxit = 500
#       )
#     )
#   }
#
#   fit <- fit_counts(start)
#   if (fit$convergence != 0) {
#     fit <- fit_counts(retry)
#   }
#   if (fit$convergence != 0) {
#     return(NA_real_)
#   }
#
#   lambda <- fit$par[3]
#   if (lambda >= 0.25) {
#     return(NA_real_)
#   }
#
#   fit$par[1] + qlogis((0.25 - lambda) / (0.5 - lambda)) / exp(fit$par[2])
# }
#
#
# # ------------paired bootstrap: refit both tasks for the same participants---------------
# fit_paired_thresholds <- function(pp_index) {
#   id_t75 <- fit_identification_threshold(
#     colSums(n_errors_pp[pp_index, , drop = FALSE]),
#     colSums(n_trials_id_pp[pp_index, , drop = FALSE])
#   )
#
#   guessed_counts <- tibble(
#     noiseLevel = noise_levels,
#     n_no = colSums(n_no_pp[pp_index, , drop = FALSE]),
#     n_trials = colSums(n_trials_no_pp[pp_index, , drop = FALSE])
#   )
#
#   guessed_fit <- fit_part2_guessed(guessed_counts)
#   no_t75 <- if (guessed_fit$converged) {
#     guessed_fit$threshold_25
#   } else {
#     NA_real_
#   }
#
#   c(
#     identification_T75 = id_t75,
#     introspection_T75 = no_t75,
#     T75_difference = no_t75 - id_t75
#   )
# }
#
# # Check that the count-based refit reproduces the plotted crossings.
# full_sample_fit <- fit_paired_thresholds(seq_len(n_pp))
# stopifnot(
#   abs(full_sample_fit["identification_T75"] - overlay_id_t75) < 1e-4,
#   abs(full_sample_fit["introspection_T75"] - overlay_no_t75) < 1e-4
# )
#
# n_boot <- 2000L
# data_distance_boot <- withr::with_seed(
#   20261213,
#   replicate(
#     n_boot,
#     fit_paired_thresholds(sample.int(n_pp, size = n_pp, replace = TRUE))
#   )
# ) %>%
#   t() %>%
#   as_tibble()
#
# n_failed <- sum(!is.finite(data_distance_boot$T75_difference))
# if (n_failed > 0) {
#   warning(n_failed, " bootstrap samples had no valid threshold pair.")
# }
# if (n_failed == n_boot) {
#   stop("No valid bootstrap samples.")
# }
#
# # Two-sided test at the 5% level using the paired percentile interval.
# # Take the difference within each resample before computing the interval.
# data_distance_pooled <- data_distance_boot %>%
#   filter(is.finite(T75_difference)) %>%
#   summarise(
#     n_participants = n_pp,
#     n_valid = n(),
#     n_requested = n_boot,
#     identification_T75 = overlay_id_t75,
#     introspection_T75 = overlay_no_t75,
#     distance = introspection_T75 - identification_T75,
#     CI_lower = quantile(T75_difference, 0.025),
#     CI_upper = quantile(T75_difference, 0.975),
#     excludes_zero = CI_lower > 0 | CI_upper < 0
#   )
#
# print(data_distance_pooled, width = Inf)


# ------------mixed model: mean within-participant threshold difference---------------
# The difference is adjusted introspection T75 minus identification T75.
# This estimates the mean individual gap, which can differ from the pooled gap.
# Each participant contributes one threshold per task. The random intercept
# accounts for pairing. The model treats fitted thresholds as observations.
# Limit this secondary analysis to complete pairs with both fits converged.
data_threshold_long <- data_overlay_by_pp %>%
  filter(
    id_converged,
    no_converged,
    is.finite(identification_T75),
    is.finite(introspection_T75)
  ) %>%
  select(
    SubID,
    review_fit,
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
  threshold ~ task + (1 | SubID),
  data = data_threshold_long,
  REML = TRUE
)

# Sensitivity check: also omit pairs flagged for review in plot 8.
model_threshold_sensitivity <- update(
  model_threshold,
  data = data_threshold_long %>% filter(!review_fit)
)


# ------------helper: estimate the mean threshold difference---------------
# Positive estimates mean higher noise for introspection than identification.
# Use lmerTest for Satterthwaite degrees of freedom in emmeans.
get_threshold_contrast <- function(model, sample_label) {
  threshold_means <- emmeans(
    model,
    ~ task,
    lmer.df = "satterthwaite"
  )

  contrast(
    threshold_means,
    method = list(T75_difference = c(-1, 1))
  ) %>%
    summary(
      infer = c(TRUE, TRUE),
      level = 0.95
    ) %>%
    as_tibble() %>%
    mutate(
      sample = sample_label,
      n_participants = nobs(model) / 2,
      singular = isSingular(model),
      .before = 1
    )
}

data_distance_mixed <- bind_rows(
  get_threshold_contrast(model_threshold, "Converged pairs"),
  get_threshold_contrast(model_threshold_sensitivity, "Unflagged pairs")
)

print(data_distance_mixed, width = Inf)


# ------------individual differences: arrange the two T75s by participant---------------
# Use the same complete, converged pairs as in the mixed model.
data_threshold_by_pp <- data_threshold_long %>%
  pivot_wider(
    names_from = task,
    values_from = threshold
  ) %>%
  rename(
    identification_T75 = Identification,
    introspection_T75 = Introspection
  )

stopifnot(!anyDuplicated(data_threshold_by_pp$SubID))

threshold_limits <- range(
  data_threshold_by_pp$identification_T75,
  data_threshold_by_pp$introspection_T75
)


# ------------helper: correlation between the two T75s---------------
get_threshold_cor <- function(df, sample_label) {
  test <- cor.test(
    df$identification_T75,
    df$introspection_T75,
    method = "pearson",
    alternative = "two.sided",
    conf.level = 0.95
  )

  tibble::tibble(
    sample = sample_label,
    n_participants = nrow(df),
    r = unname(test$estimate),
    CI_lower = test$conf.int[1],
    CI_upper = test$conf.int[2],
    p_value = test$p.value
  )
}

# Use the same Pearson test for the plot and the results table.
threshold_cor_main <- get_threshold_cor(data_threshold_by_pp, "Converged pairs")
threshold_cor_label <- with(
  threshold_cor_main,
  sprintf(
    "r = %.3f, p %s",
    r,
    ifelse(p_value < 0.001, "< 0.001", sprintf("= %.3f", p_value))
  )
)


# ------------plot 9: identification T75 vs. adjusted introspection T75---------------
# Each point is one participant. Above the diagonal, adjusted introspection T75 is higher.
my_plot_threshold_cor <- ggplot() +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_smooth(
    data = data_threshold_by_pp,
    aes(x = identification_T75, y = introspection_T75),
    method = "lm",
    formula = y ~ x,
    se = TRUE,
    level = 0.95,
    color = "black",
    fill = "grey",
    alpha = 0.3,
    linewidth = 1.0
  ) +
  geom_point(
    data = data_threshold_by_pp,
    aes(
      x = identification_T75,
      y = introspection_T75,
      shape = review_fit
    ),
    size = 3,
    color = "black",
    alpha = 0.7
  ) +
  annotate(
    "text",
    x = Inf,
    y = -Inf,
    hjust = 1.1,
    vjust = -1,
    label = threshold_cor_label,
    size = 4,
    color = "black"
  ) +
  scale_shape_manual(
    values = c("FALSE" = 16, "TRUE" = 1),
    labels = c("FALSE" = "Converged", "TRUE" = "Converged (flagged for review)"),
    name = NULL
  ) +
  coord_fixed(
    xlim = threshold_limits,
    ylim = threshold_limits
  ) +
  labs(
    x = "Identification T75",
    y = "Adjusted Introspection T75"
  ) +
  my_plot_theme +
  theme(
    legend.position = "top",
    legend.key = element_blank(),
    plot.caption = element_text(
      hjust = 0,
      size = 10,
      margin = margin(t = 10)
    )
  )


my_plot_threshold_cor


# ------------analysis: correlation between the two T75s across participants---------------
# Do participants who tolerate more noise at 75% correct also reach 25% recoded "No"
# at higher noise levels? H0: the population Pearson correlation is zero.
# This tests linear association across participants, separate from the mean gap.
# Repeat without the pairs flagged for review in plot 8.
data_threshold_cor <- bind_rows(
  threshold_cor_main,
  get_threshold_cor(
    data_threshold_by_pp %>% filter(!review_fit),
    "Unflagged pairs"
  )
)

print(data_threshold_cor, width = Inf)


# ------------save overlay outputs---------------
to_save_overlay <- FALSE
OVERLAY_PATH <- file.path(guess_dir, "comparison")

if (to_save_overlay) {
  dir.create(OVERLAY_PATH, showWarnings = FALSE, recursive = TRUE)

  write_csv(
    data_overlay_summary,
    file.path(OVERLAY_PATH, "pooled_comparison.csv")
  )
  write_csv(
    data_overlay_by_pp,
    file.path(OVERLAY_PATH, "individual_comparisons.csv")
  )

  ggsave(
    filename = file.path(OVERLAY_PATH, "pooled_curves.png"),
    plot = my_plot_psycho_overlay,
    width = 9,
    height = 6.4,
    device = "png",
    type = "cairo",
    dpi = 240,
    bg = "white"
  )
  ggsave(
    filename = file.path(OVERLAY_PATH, "performance_by_intensity.png"),
    plot = my_plot_psycho_overlay_performance,
    width = 9,
    height = 6.4,
    device = "png",
    type = "cairo",
    dpi = 240,
    bg = "white"
  )

  ggsave(
    filename = file.path(OVERLAY_PATH, "performance_by_intensity.pdf"),
    plot = my_plot_psycho_overlay_performance,
    width = 9,
    height = 6.4,
    device = cairo_pdf,
    bg = "white"
  )

  ggsave(
    filename = file.path(OVERLAY_PATH, "pooled_curves.pdf"),
    plot = my_plot_psycho_overlay,
    width = 9,
    height = 6.4,
    device = cairo_pdf,
    bg = "white"
  )
  ggsave(
    filename = file.path(OVERLAY_PATH, "individual_curves.pdf"),
    plot = my_plot_psycho_overlay_by_pp,
    width = 12,
    height = 15,
    device = cairo_pdf,
    bg = "white"
  )

  ggsave(
    filename = file.path(OVERLAY_PATH, "individual_curves.png"),
    plot = my_plot_psycho_overlay_by_pp,
    width = 12,
    height = 15,
    device = "png",
    type = "cairo",
    dpi = 150,
    bg = "white"
  )

  ggsave(
    filename = file.path(OVERLAY_PATH, "threshold_correlation.png"),
    plot = my_plot_threshold_cor,
    width = 7,
    height = 7,
    device = "png",
    type = "cairo",
    dpi = 150,
    bg = "white"
  )
}


# ------------Part 1 SDT: calculate d' and c by participant---------------
# Signal = letter; Noise = digit.
# Hautus (1995) log-linear correction: (k + 0.5) / (n + 1) avoids infinite z-scores.
# Negative c = bias toward responding "Letter"; positive c = bias toward "Digit".
data_sdt_by_pp <- data_part1 %>%
  filter(
    trialType %in% c("letter", "digit"),
    # Use the keys recorded on each trial, whichever mapping was assigned.
    !is.na(letterKey),
    !is.na(digitKey),
    letterKey != digitKey,
    idKey == letterKey | idKey == digitKey
  ) %>%
  mutate(
    is_letter = trialType == "letter",
    resp_letter = idKey == letterKey
  ) %>%
  group_by(SubID, noiseLevel) %>%
  summarise(
    n_letter = sum(is_letter),
    n_digit = sum(!is_letter),
    n_hit = sum(is_letter & resp_letter),
    n_fa = sum(!is_letter & resp_letter),
    hit_rate_raw = n_hit / n_letter,
    fa_rate_raw = n_fa / n_digit,
    hit_rate_adj = (n_hit + 0.5) / (n_letter + 1),
    fa_rate_adj = (n_fa + 0.5) / (n_digit + 1),
    z_hit = qnorm(hit_rate_adj),
    z_fa = qnorm(fa_rate_adj),
    d_prime = z_hit - z_fa,
    criterion_c = -0.5 * (z_hit + z_fa),
    .groups = "drop"
  )

print(data_sdt_by_pp)


# ------------Part 1 SDT: arrange long format for plotting---------------
sdt_metric_levels <- c("d_prime", "criterion_c")
sdt_metric_labels <- c(
  d_prime = "Sensitivity (d')",
  criterion_c = "Response Bias (c)"
)

data_sdt_long_by_pp <- data_sdt_by_pp %>%
  select(
    SubID,
    noiseLevel,
    d_prime,
    criterion_c
  ) %>%
  tidyr::pivot_longer(
    cols = c(d_prime, criterion_c),
    names_to = "metric",
    values_to = "value"
  ) %>%
  mutate(
    metric = factor(
      metric,
      levels = sdt_metric_levels,
      labels = unname(sdt_metric_labels[sdt_metric_levels])
    )
  )


# ------------Part 1 SDT: arrange across-participant summary---------------
data_sdt_across_pp <- data_sdt_long_by_pp %>%
  group_by(metric, noiseLevel) %>%
  summarise(
    n = sum(!is.na(value)),
    value_sd = sd(value, na.rm = TRUE),
    value_mean = mean(value, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    value_SEM = if_else(n > 1, value_sd / sqrt(n), NA_real_),
    value_CI = if_else(
      n > 1,
      value_SEM * qt(0.975, pmax(n - 1, 1)),
      NA_real_
    )
  )


sdt_cols <- c(
  "Sensitivity (d')" = "#c3b5e8",
  "Response Bias (c)" = "#e6a0a9"
)


# ------------plot 10: individual d' and c across noise levels---------------
my_plot_sdt_by_pp <- ggplot() +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_line(
    data = data_sdt_long_by_pp,
    aes(
      x = noiseLevel,
      y = value,
      color = metric,
      group = metric
    ),
    linewidth = 0.9
  ) +
  geom_point(
    data = data_sdt_long_by_pp,
    aes(
      x = noiseLevel,
      y = value,
      color = metric,
      group = metric
    ),
    size = 2.4
  ) +
  facet_wrap(~ SubID) +
  scale_color_manual(
    values = sdt_cols,
    name = NULL
  ) +
  scale_x_continuous(
    breaks = seq(0, 0.6, by = 0.1)
  ) +
  labs(
    x = "Noise Level",
    y = "SDT Value",
    caption = "Signal = Letter, Noise = Digit. Negative c = bias toward 'Letter'; positive c = bias toward 'Digit'."
  ) +
  my_plot_theme +
  theme(
    legend.position = "top",
    legend.justification = "left",
    legend.key = element_blank(),
    plot.caption = element_text(
      hjust = 0,
      size = 9,
      margin = margin(t = 10)
    )
  )


my_plot_sdt_by_pp


# ------------plot 11a: across-participant sensitivity (d')---------------
data_sdt_d_prime_by_pp <- data_sdt_long_by_pp %>%
  filter(
    metric == sdt_metric_labels[["d_prime"]]
  )

data_sdt_d_prime_across_pp <- data_sdt_across_pp %>%
  filter(
    metric == sdt_metric_labels[["d_prime"]]
  )


plot_sdt_d_prime <- ggplot() +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_point(
    data = data_sdt_d_prime_by_pp,
    aes(x = noiseLevel, y = value, color = metric),
    position = position_jitter(width = 0.012, height = 0, seed = 20261213),
    size = 1.8,
    alpha = 0.35,
    show.legend = FALSE
  ) +
  geom_line(
    data = data_sdt_d_prime_across_pp,
    aes(x = noiseLevel, y = value_mean, color = metric),
    linewidth = 1.1,
    show.legend = FALSE
  ) +
  geom_errorbar(
    data = data_sdt_d_prime_across_pp,
    aes(
      x = noiseLevel,
      ymin = value_mean - value_CI,
      ymax = value_mean + value_CI
    ),
    width = 0.0,
    linewidth = 0.6,
    color = "black",
    na.rm = TRUE
  ) +
  geom_point(
    data = data_sdt_d_prime_across_pp,
    aes(x = noiseLevel, y = value_mean),
    size = 3.2,
    color = "black",
    alpha = 0.7
  ) +
  scale_color_manual(
    values = sdt_cols,
    guide = "none"
  ) +
  scale_x_continuous(
    breaks = seq(0, 0.6, by = 0.1)
  ) +
  labs(
    x = "Noise Level",
    y = sdt_metric_labels[["d_prime"]]
  ) +
  my_plot_theme


# ------------plot 11b: across-participant response bias (c)---------------
data_sdt_criterion_c_by_pp <- data_sdt_long_by_pp %>%
  filter(
    metric == sdt_metric_labels[["criterion_c"]]
  )

data_sdt_criterion_c_across_pp <- data_sdt_across_pp %>%
  filter(
    metric == sdt_metric_labels[["criterion_c"]]
  )


plot_sdt_criterion_c <- ggplot() +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_point(
    data = data_sdt_criterion_c_by_pp,
    aes(x = noiseLevel, y = value, color = metric),
    position = position_jitter(width = 0.012, height = 0, seed = 20261213),
    size = 1.8,
    alpha = 0.35,
    show.legend = FALSE
  ) +
  geom_line(
    data = data_sdt_criterion_c_across_pp,
    aes(x = noiseLevel, y = value_mean, color = metric),
    linewidth = 1.1,
    show.legend = FALSE
  ) +
  geom_errorbar(
    data = data_sdt_criterion_c_across_pp,
    aes(
      x = noiseLevel,
      ymin = value_mean - value_CI,
      ymax = value_mean + value_CI
    ),
    width = 0.0,
    linewidth = 0.6,
    color = "black",
    na.rm = TRUE
  ) +
  geom_point(
    data = data_sdt_criterion_c_across_pp,
    aes(x = noiseLevel, y = value_mean),
    size = 3.2,
    color = "black",
    alpha = 0.7
  ) +
  scale_color_manual(
    values = sdt_cols,
    guide = "none"
  ) +
  scale_x_continuous(
    breaks = seq(0, 0.6, by = 0.1)
  ) +
  labs(
    x = "Noise Level",
    y = sdt_metric_labels[["criterion_c"]]
  ) +
  my_plot_theme


# ------------plot 11: across-participant d' and c across noise levels---------------
my_plot_sdt_across_pp <- patchwork::wrap_plots(
  plot_sdt_d_prime,
  plot_sdt_criterion_c,
  nrow = 1
) +
  patchwork::plot_annotation(
    caption = "Signal = Letter, Noise = Digit. Negative c = bias toward 'Letter'; positive c = bias toward 'Digit'.",
    theme = theme(
      plot.caption = element_text(
        hjust = 0,
        size = 9,
        margin = margin(t = 10)
      )
    )
  )


my_plot_sdt_across_pp


# ------------Part 2: Letter vs. Digit Yes/No bias by participant---------------
# These category analyses describe actual reports and use no psychometric fits.
# Compare P("Yes") for Letters vs. Digits at each noise level.
# Positive (Letter - Digit) = higher "Yes" rate for Letters.
# Negative (Letter - Digit) = higher "Yes" rate for Digits.
data_intro_cat_by_pp <- data_part2 %>%
  filter(
    trialType %in% c("letter", "digit"),
    !is.na(introYes)
  ) %>%
  mutate(
    trialType = factor(
      trialType,
      levels = c("letter", "digit"),
      labels = c("Letter", "Digit")
    )
  ) %>%
  group_by(SubID, noiseLevel, trialType) %>%
  summarise(
    n_trials = n(),
    yes_rate = mean(introYes),
    no_rate = mean(introNo),
    .groups = "drop"
  )


# ------------Part 2: arrange individual Letter - Digit differences---------------
# Paired Letter - Digit difference in "Yes" rate within each participant
data_intro_bias_by_pp <- data_intro_cat_by_pp %>%
  select(
    SubID,
    noiseLevel,
    trialType,
    yes_rate
  ) %>%
  tidyr::pivot_wider(
    names_from = trialType,
    values_from = yes_rate
  ) %>%
  mutate(
    yes_diff_letter_minus_digit = Letter - Digit
  )

print(data_intro_bias_by_pp)


# ------------Part 2: arrange across-participant category & bias summaries---------------
data_intro_cat_across_pp <- data_intro_cat_by_pp %>%
  group_by(noiseLevel, trialType) %>%
  summarise(
    n = sum(!is.na(yes_rate)),
    yes_rate_sd = sd(yes_rate, na.rm = TRUE),
    yes_rate_mean = mean(yes_rate, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    yes_rate_SEM = if_else(n > 1, yes_rate_sd / sqrt(n), NA_real_),
    yes_rate_CI = if_else(
      n > 1,
      yes_rate_SEM * qt(0.975, pmax(n - 1, 1)),
      NA_real_
    )
  )

data_intro_bias_across_pp <- data_intro_bias_by_pp %>%
  group_by(noiseLevel) %>%
  summarise(
    n = sum(!is.na(yes_diff_letter_minus_digit)),
    diff_sd = sd(yes_diff_letter_minus_digit, na.rm = TRUE),
    diff_mean = mean(yes_diff_letter_minus_digit, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    diff_SEM = if_else(n > 1, diff_sd / sqrt(n), NA_real_),
    diff_CI = if_else(
      n > 1,
      diff_SEM * qt(0.975, pmax(n - 1, 1)),
      NA_real_
    )
  )


cat_cols <- c(
  "Letter" = "#c3b5e8",
  "Digit" = "#e6a0a9"
)


# ------------plot 12: individual Part 2 "Yes" rate (Letter vs. Digit)---------------
my_plot_intro_cat_by_pp <- ggplot() +
  geom_hline(
    yintercept = 0.5,
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_line(
    data = data_intro_cat_by_pp,
    aes(
      x = noiseLevel,
      y = yes_rate,
      color = trialType,
      group = trialType
    ),
    linewidth = 0.9
  ) +
  geom_point(
    data = data_intro_cat_by_pp,
    aes(
      x = noiseLevel,
      y = yes_rate,
      color = trialType,
      group = trialType
    ),
    size = 2.4
  ) +
  facet_wrap(~ SubID) +
  scale_color_manual(
    values = cat_cols,
    name = "Stimulus"
  ) +
  scale_x_continuous(
    breaks = seq(0, 0.6, by = 0.1)
  ) +
  scale_y_continuous(
    limits = c(0, 1.02),
    breaks = seq(0, 1.0, by = 0.2),
    labels = function(x) paste0(round(x * 100), "%")
  ) +
  labs(
    x = "Noise Level",
    y = "Introspective 'Yes' Responses (%)"
  ) +
  my_plot_theme +
  theme(
    legend.position = "top",
    legend.justification = "left",
    legend.key = element_blank()
  )


my_plot_intro_cat_by_pp


# ------------plot 13: across-participant Part 2 Letter - Digit bias---------------
my_plot_intro_bias_across_pp <- ggplot() +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_point(
    data = data_intro_bias_by_pp,
    aes(x = noiseLevel, y = yes_diff_letter_minus_digit),
    position = position_jitter(width = 0.012, height = 0, seed = 20261213),
    size = 1.8,
    alpha = 0.35,
    color = "#707070"
  ) +
  geom_line(
    data = data_intro_bias_across_pp,
    aes(x = noiseLevel, y = diff_mean),
    color = "#e6a0a9",
    linewidth = 1.1
  ) +
  geom_errorbar(
    data = data_intro_bias_across_pp,
    aes(
      x = noiseLevel,
      ymin = diff_mean - diff_CI,
      ymax = diff_mean + diff_CI
    ),
    width = 0.0,
    linewidth = 0.6,
    color = "black",
    na.rm = TRUE
  ) +
  geom_point(
    data = data_intro_bias_across_pp,
    aes(x = noiseLevel, y = diff_mean),
    size = 3.2,
    color = "black",
    alpha = 0.7
  ) +
  scale_x_continuous(
    breaks = seq(0, 0.6, by = 0.1)
  ) +
  scale_y_continuous(
    labels = function(x) paste0(ifelse(x > 0, "+", ""), round(x * 100), "%")
  ) +
  labs(
    x = "Noise Level",
    y = "Introspection 'Yes' Bias\n(Letter \u2212 Digit, %)",
    caption = "Positive = more 'Yes' responses for Letters; negative = more 'Yes' responses for Digits."
  ) +
  my_plot_theme +
  theme(
    plot.caption = element_text(
      hjust = 0,
      size = 9,
      margin = margin(t = 10)
    )
  )


my_plot_intro_bias_across_pp


# ------------Part 2: do Yes responses depend on stimulus category?---------------
# Yes = "I would have identified it without the preview". Part 2 has no
# observed correct/incorrect outcome against which to score that judgment.
# Compare Yes rates for actual letters and digits at the same noise level.
data_yes_by_pp <- data_part2 %>%
  filter(
    trialType %in% c("letter", "digit")
  ) %>%
  group_by(SubID, noiseLevel, trialType) %>%
  summarise(
    n_trials = n(),
    n_yes = sum(introYes),
    yes_rate = n_yes / n_trials,
    .groups = "drop"
  )

# Keep the same paired sample for the curves, contrasts and interaction.
data_yes_gap_by_pp <- data_yes_by_pp %>%
  select(
    SubID,
    noiseLevel,
    trialType,
    yes_rate
  ) %>%
  pivot_wider(
    names_from = trialType,
    values_from = yes_rate
  ) %>%
  filter(
    !is.na(letter),
    !is.na(digit)
  ) %>%
  group_by(SubID) %>%
  filter(
    n() == n_distinct(data_yes_by_pp$noiseLevel)
  ) %>%
  ungroup() %>%
  mutate(
    gap_pp = 100 * (letter - digit)
  )


# ------------helper: paired test of Letter - Digit differences---------------
# One paired difference per participant, in percentage points.
# Positive values mean more Yes responses for letters.
test_yes_gap <- function(gap_pp) {
  fit <- t.test(gap_pp, mu = 0)
  tibble(
    n = length(gap_pp),
    mean_gap_pp = mean(gap_pp),
    ci_low = fit$conf.int[1],
    ci_high = fit$conf.int[2],
    t = unname(fit$statistic),
    df = unname(fit$parameter),
    p = fit$p.value
  )
}


# ------------Part 2: compare the paired "Yes" rates---------------
# Overall category difference, giving each noise level equal weight.
data_yes_gap_overall <- data_yes_gap_by_pp %>%
  group_by(SubID) %>%
  summarise(
    avg_gap = mean(gap_pp),
    .groups = "drop"
  ) %>%
  summarise(
    test_yes_gap(avg_gap)
  )

# Follow-up tests at each noise level. CIs are pointwise, p-values use Holm.
data_yes_gap_by_noise <- data_yes_gap_by_pp %>%
  group_by(noiseLevel) %>%
  summarise(
    test_yes_gap(gap_pp),
    .groups = "drop"
  ) %>%
  mutate(
    p_holm = p.adjust(p, method = "holm")
  )

print(data_yes_gap_overall, width = Inf)
print(data_yes_gap_by_noise, width = Inf)


# ------------Part 2: category by noise interaction---------------
# Category x noise interaction on the probability scale. Each row is one
# participant. Test whether all adjacent changes in the gap have mean zero.
# This repeated-measures multivariate test allows a nonlinear noise effect.
yes_gap_matrix <- data_yes_gap_by_pp %>%
  select(
    SubID,
    noiseLevel,
    gap_pp
  ) %>%
  pivot_wider(
    names_from = noiseLevel,
    values_from = gap_pp,
    names_sort = TRUE
  ) %>%
  select(-SubID) %>%
  as.matrix()

yes_gap_changes <- t(diff(t(yes_gap_matrix)))
test_yes_interaction <- summary(
  manova(yes_gap_changes ~ 1),
  intercept = TRUE,
  test = "Pillai"
)
print(test_yes_interaction)


# ------------Part 2: arrange paired individual "Yes" rates---------------
data_yes_paired_by_pp <- data_yes_by_pp %>%
  semi_join(
    data_yes_gap_by_pp,
    by = c("SubID", "noiseLevel")
  )

yes_cols <- c(
  letter = "#7655AC",
  digit = "#C45467"
)


# ------------plot 14: individual "Yes" rates for paired categories---------------
my_plot_yes_by_pp <- ggplot() +
  geom_line(
    data = data_yes_paired_by_pp,
    aes(
      x = noiseLevel,
      y = yes_rate,
      color = trialType
    ),
    linewidth = 0.8
  ) +
  geom_point(
    data = data_yes_paired_by_pp,
    aes(
      x = noiseLevel,
      y = yes_rate,
      color = trialType
    ),
    size = 1.8
  ) +
  facet_wrap(
    ~ SubID,
    ncol = 4
  ) +
  scale_color_manual(
    values = yes_cols,
    breaks = c("letter", "digit"),
    labels = c("Letter", "Digit"),
    name = NULL
  ) +
  scale_x_continuous(
    breaks = sort(unique(data_yes_by_pp$noiseLevel))
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.25),
    labels = scales::label_percent(accuracy = 1)
  ) +
  labs(
    x = "Noise Level",
    y = "Yes Responses"
  ) +
  my_plot_theme +
  theme(
    legend.position = "top",
    axis.text = element_text(size = 9)
  )


my_plot_yes_by_pp


# ------------Part 2: arrange across-participant "Yes" rates---------------
data_yes_across_pp <- data_yes_paired_by_pp %>%
  group_by(noiseLevel, trialType) %>%
  summarise(
    n = n(),
    mean_yes = mean(yes_rate),
    ci = qt(0.975, n - 1) * sd(yes_rate) / sqrt(n),
    .groups = "drop"
  )


# ------------plot 15a: across-participant "Yes" rates by category---------------
# Slightly offset the two categories to separate overlapping intervals.
yes_dodge <- position_dodge(width = 0.018)

plot_yes_rates <- ggplot() +
  geom_line(
    data = data_yes_across_pp,
    aes(
      x = noiseLevel,
      y = mean_yes,
      color = trialType
    ),
    position = yes_dodge,
    linewidth = 1
  ) +
  geom_errorbar(
    data = data_yes_across_pp,
    aes(
      x = noiseLevel,
      y = mean_yes,
      ymin = mean_yes - ci,
      ymax = mean_yes + ci,
      color = trialType
    ),
    position = yes_dodge,
    width = 0.012,
    linewidth = 0.6
  ) +
  geom_point(
    data = data_yes_across_pp,
    aes(
      x = noiseLevel,
      y = mean_yes,
      color = trialType
    ),
    position = yes_dodge,
    size = 2.8
  ) +
  scale_color_manual(
    values = yes_cols,
    breaks = c("letter", "digit"),
    labels = c("Letter", "Digit"),
    name = NULL
  ) +
  scale_x_continuous(
    breaks = sort(unique(data_yes_by_pp$noiseLevel))
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.25),
    labels = scales::label_percent(accuracy = 1)
  ) +
  labs(
    x = "Noise Level",
    y = "Yes Responses"
  ) +
  my_plot_theme +
  theme(
    legend.position = "top",
    legend.justification = "left"
  )


# ------------plot 15b: paired Letter - Digit differences in "Yes" rates---------------
plot_yes_gap <- ggplot() +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_point(
    data = data_yes_gap_by_pp,
    aes(x = noiseLevel, y = gap_pp),
    position = position_jitter(width = 0.012, height = 0, seed = 20261213),
    color = "#56758D",
    alpha = 0.3,
    size = 1.8
  ) +
  geom_line(
    data = data_yes_gap_by_noise,
    aes(x = noiseLevel, y = mean_gap_pp),
    color = "#355C75",
    linewidth = 1
  ) +
  geom_errorbar(
    data = data_yes_gap_by_noise,
    aes(
      x = noiseLevel,
      y = mean_gap_pp,
      ymin = ci_low,
      ymax = ci_high
    ),
    width = 0.012,
    linewidth = 0.6
  ) +
  geom_point(
    data = data_yes_gap_by_noise,
    aes(x = noiseLevel, y = mean_gap_pp),
    size = 2.8
  ) +
  scale_x_continuous(
    breaks = sort(unique(data_yes_by_pp$noiseLevel))
  ) +
  labs(
    x = "Noise Level",
    y = "Letter - Digit (percentage points)"
  ) +
  my_plot_theme


# ------------plot 15: across-participant "Yes" rates and paired differences---------------
my_plot_yes_across_pp <- patchwork::wrap_plots(
  plot_yes_rates,
  plot_yes_gap,
  nrow = 1
) +
  patchwork::plot_annotation(
    caption = paste(
      "Positive: more Yes responses for letters."
    ),
    theme = theme(
      plot.caption = element_text(
        hjust = 0,
        size = 9,
        margin = margin(t = 10)
      )
    )
  )


my_plot_yes_across_pp


# ------------Parts 1 and 2: compare letter minus digit gaps---------------
# In Part 1, accuracy on letters is the hit rate and accuracy on digits
# is the correct rejection rate. Use raw rates for both tasks.
# With equal counts, the accuracy gap also equals 2 * P(response Letter) - 1
# on the proportion scale. It does not isolate perceptual sensitivity.
data_task_gaps <- data_sdt_by_pp %>%
  transmute(
    SubID,
    noiseLevel,
    accuracy_pp = 100 * (hit_rate_raw - (1 - fa_rate_raw))
  ) %>%
  inner_join(
    data_yes_gap_by_pp %>%
      select(
        SubID,
        noiseLevel,
        yes_pp = gap_pp
      ),
    by = c("SubID", "noiseLevel"),
    relationship = "one-to-one"
  ) %>%
  filter(
    is.finite(accuracy_pp),
    is.finite(yes_pp)
  ) %>%
  group_by(SubID) %>%
  filter(
    n() == n_distinct(data_yes_by_pp$noiseLevel)
  ) %>%
  ungroup() %>%
  arrange(SubID, noiseLevel) %>%
  mutate(
    difference_pp = accuracy_pp - yes_pp
  )

# Match conditions, not individual trials. Positive difference_pp means
# the letter advantage is larger in accuracy than in Yes responses.
data_task_gap_means <- data_task_gaps %>%
  group_by(SubID) %>%
  summarise(
    accuracy_pp = mean(accuracy_pp),
    yes_pp = mean(yes_pp),
    difference_pp = mean(difference_pp),
    .groups = "drop"
  )


# ------------helper: summarise paired differences between tasks---------------
# Reuse the one-sample t test on each participant's paired difference.
summarise_task_gaps <- function(df) {
  df %>%
    summarise(
      accuracy_gap = mean(accuracy_pp),
      yes_gap = mean(yes_pp),
      test_yes_gap(difference_pp),
      .groups = "drop"
    ) %>%
    rename(
      accuracy_minus_yes = mean_gap_pp
    )
}

data_task_gap_overall <- summarise_task_gaps(data_task_gap_means)
data_task_gap_by_noise <- data_task_gaps %>%
  group_by(noiseLevel) %>%
  summarise_task_gaps() %>%
  mutate(
    p_holm = p.adjust(p, method = "holm")
  )

print(data_task_gap_overall, width = Inf)
print(data_task_gap_by_noise, width = Inf)


# ------------Parts 1 and 2: task by category by noise interaction---------------
# Task x category x noise on the percentage-point scale. Test whether
# the paired difference is constant across the seven noise levels.
task_diff_matrix <- data_task_gaps %>%
  select(
    SubID,
    noiseLevel,
    difference_pp
  ) %>%
  pivot_wider(
    names_from = noiseLevel,
    values_from = difference_pp,
    names_sort = TRUE
  ) %>%
  select(-SubID) %>%
  as.matrix()

task_gap_changes <- t(diff(t(task_diff_matrix)))
test_task_gap_interaction <- summary(
  manova(task_gap_changes ~ 1),
  intercept = TRUE,
  test = "Pillai"
)
print(test_task_gap_interaction)


# ------------Do the same participants show larger gaps in both tasks?---------------
# Between participants: one pair of averages per person. Round only to
# preserve ties in the ranks of rates calculated from equal trial counts.
test_task_gap_pearson <- with(
  data_task_gap_means,
  cor.test(accuracy_pp, yes_pp)
)

test_task_gap_spearman <- with(
  data_task_gap_means,
  cor.test(
    round(accuracy_pp, 10),
    round(yes_pp, 10),
    method = "spearman",
    exact = FALSE
  )
)

task_gap_loo_r <- with(
  data_task_gap_means,
  vapply(
    seq_along(SubID),
    function(i) cor(accuracy_pp[-i], yes_pp[-i]),
    numeric(1)
  )
)

print(test_task_gap_pearson)
print(test_task_gap_spearman)
print(range(task_gap_loo_r))


# ------------Parts 1 and 2: arrange within-participant differences---------------
# Within participants: remove each person's average and the group trend
# at each noise level. Shuffle whole Yes profiles across people to preserve
# dependence across noise levels under the null of unrelated profiles.
gap_residuals <- data_task_gaps %>%
  group_by(SubID) %>%
  mutate(
    accuracy_pp = accuracy_pp - mean(accuracy_pp),
    yes_pp = yes_pp - mean(yes_pp)
  ) %>%
  group_by(noiseLevel) %>%
  mutate(
    accuracy_pp = accuracy_pp - mean(accuracy_pp),
    yes_pp = yes_pp - mean(yes_pp)
  ) %>%
  ungroup() %>%
  arrange(SubID, noiseLevel)

test_gap_profiles <- function(df, draws = 9999) {
  n_people <- n_distinct(df$SubID)

  x <- matrix(
    df$accuracy_pp,
    nrow = n_people,
    byrow = TRUE
  )

  y <- matrix(
    df$yes_pp,
    nrow = n_people,
    byrow = TRUE
  )

  r <- cor(c(x), c(y))

  null_r <- withr::with_seed(
    20261213,
    replicate(
      draws,
      cor(c(x), c(y[sample.int(n_people), ]))
    )
  )

  tibble(
    n = n_people,
    r = r,
    p_perm = (1 + sum(abs(null_r) >= abs(r))) / (draws + 1)
  )
}

data_task_gap_profiles <- test_gap_profiles(gap_residuals)
print(data_task_gap_profiles)


# ------------Parts 1 and 2: arrange individual Letter - Digit gaps---------------
data_task_gap_long <- data_task_gaps %>%
  select(
    SubID,
    noiseLevel,
    Accuracy = accuracy_pp,
    Introspection = yes_pp
  ) %>%
  pivot_longer(
    cols = c(Accuracy, Introspection),
    names_to = "task",
    values_to = "gap"
  )


# ------------Parts 1 and 2: arrange across-participant Letter - Digit gaps---------------
data_task_gap_curves <- data_task_gap_long %>%
  group_by(noiseLevel, task) %>%
  summarise(
    mean_gap = mean(gap),
    ci = qt(0.975, n() - 1) * sd(gap) / sqrt(n()),
    .groups = "drop"
  )

# Give the two averaged panels the same vertical scale and separate the intervals.
task_gap_limits <- range(
  data_task_gap_curves$mean_gap - data_task_gap_curves$ci,
  data_task_gap_curves$mean_gap + data_task_gap_curves$ci,
  data_task_gap_by_noise$ci_low,
  data_task_gap_by_noise$ci_high,
  0
)

task_gap_dodge <- position_dodge(width = 0.018)


# ------------plot 16a: across-participant Letter - Digit gaps by task---------------
plot_task_gaps <- ggplot() +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey55"
  ) +
  geom_line(
    data = data_task_gap_curves,
    aes(
      x = noiseLevel,
      y = mean_gap,
      color = task
    ),
    position = task_gap_dodge,
    linewidth = 1
  ) +
  geom_errorbar(
    data = data_task_gap_curves,
    aes(
      x = noiseLevel,
      y = mean_gap,
      ymin = mean_gap - ci,
      ymax = mean_gap + ci,
      color = task
    ),
    position = task_gap_dodge,
    width = 0.012
  ) +
  geom_point(
    data = data_task_gap_curves,
    aes(
      x = noiseLevel,
      y = mean_gap,
      color = task
    ),
    position = task_gap_dodge,
    size = 2.8
  ) +
  scale_color_manual(
    values = c(
      Accuracy = "#c3b5e8",
      Introspection = "#e6a0a9"
    ),
    labels = c("Identification accuracy", "Introspective Yes rate"),
    name = NULL
  ) +
  scale_y_continuous(
    limits = task_gap_limits
  ) +
  scale_x_continuous(
    breaks = sort(unique(data_yes_by_pp$noiseLevel))
  ) +
  labs(
    x = "Noise Level",
    y = "Letter - Digit (percentage points)"
  ) +
  my_plot_theme +
  theme(
    legend.position = "top",
    legend.justification = "left"
  )


# ------------plot 16b: difference between the two tasks---------------
plot_task_gap_difference <- ggplot() +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey55"
  ) +
  geom_line(
    data = data_task_gap_by_noise,
    aes(x = noiseLevel, y = accuracy_minus_yes),
    linewidth = 1,
    color = "#355C75"
  ) +
  geom_errorbar(
    data = data_task_gap_by_noise,
    aes(
      x = noiseLevel,
      y = accuracy_minus_yes,
      ymin = ci_low,
      ymax = ci_high
    ),
    width = 0.012
  ) +
  geom_point(
    data = data_task_gap_by_noise,
    aes(x = noiseLevel, y = accuracy_minus_yes),
    size = 2.8
  ) +
  scale_y_continuous(
    limits = task_gap_limits
  ) +
  scale_x_continuous(
    breaks = sort(unique(data_yes_by_pp$noiseLevel))
  ) +
  labs(
    x = "Noise Level",
    y = "Accuracy Gap - Yes Gap (pp)"
  ) +
  my_plot_theme


# ------------plot 16: Letter - Digit gaps in the two tasks---------------
my_plot_task_gaps <- patchwork::wrap_plots(
  plot_task_gaps,
  plot_task_gap_difference,
  nrow = 1
) +
  patchwork::plot_annotation(
    caption = "95% CIs",
    theme = theme(
      plot.caption = element_text(
        hjust = 0,
        size = 9,
        margin = margin(t = 10)
      )
    )
  )


my_plot_task_gaps


# ------------plot 17: individual Letter - Digit gaps in the two tasks---------------
my_plot_task_gaps_by_pp <- ggplot() +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey55"
  ) +
  geom_line(
    data = data_task_gap_long,
    aes(
      x = noiseLevel,
      y = gap,
      color = task
    ),
    linewidth = 0.8
  ) +
  geom_point(
    data = data_task_gap_long,
    aes(
      x = noiseLevel,
      y = gap,
      color = task
    ),
    size = 1.8
  ) +
  facet_wrap(
    ~ SubID,
    ncol = 4
  ) +
  scale_color_manual(
    values = c(
      Accuracy = "#c3b5e8",
      Introspection = "#e6a0a9"
    ),
    labels = c("Identification accuracy", "Introspective Yes rate"),
    name = NULL
  ) +
  scale_x_continuous(
    breaks = sort(unique(data_yes_by_pp$noiseLevel))
  ) +
  labs(
    x = "Noise Level",
    y = "Letter - Digit (percentage points)"
  ) +
  my_plot_theme +
  theme(
    legend.position = "top",
    axis.text = element_text(size = 9)
  )


my_plot_task_gaps_by_pp

