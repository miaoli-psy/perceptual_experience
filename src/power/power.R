# Simulation-based power for the threshold LMM in src/analysis/analysis.R.
# Run Rscript src/power/power.R from the project root, or source("power.R")
# from src/power. Requires lme4, lmerTest, emmeans and ggplot2.
# Kumle, Vo & Draschkow (2021), https://doi.org/10.3758/s13428-021-01546-0
#
# N counts new analyzable participants, each with one fitted threshold per task.
# These projections condition on pilot estimates. They do not measure achieved
# power in the sample that supplied the parameters.

# ------------settings and input---------------
participant_n <- seq(10L, 60L, 10L)
alpha <- 0.05
n_sim <- as.integer(Sys.getenv("POWER_NSIM", "100000"))
seed <- 20261213L
gap_scales <- c(1, 0.75, 0.50, 0)  # 0 checks false positives under the null
stopifnot(n_sim >= 1L, alpha > 0, alpha < 1, all(participant_n >= 3))
for (pkg in c("lme4", "lmerTest", "emmeans", "ggplot2")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Please install ", pkg)
}

roots <- c(".", "..", "../..")
root <- roots[file.exists(file.path(roots, "src/analysis/analysis.R"))][1]
if (is.na(root)) stop("Run from the project root, src, src/analysis or src/power.")
root <- normalizePath(root, winslash = "/")
input <- file.path(root, "src/analysis/overlay/individual_comparisons.csv")
trials <- file.path(root, "data_preprocessed/data_introspection_2task.csv")
out <- file.path(root, Sys.getenv("POWER_OUTPUT", "results/power"))
if (!file.exists(input) || (file.exists(trials) && file.mtime(trials) > file.mtime(input))) {
  stop("Refresh individual_comparisons.csv using to_save_overlay = TRUE in analysis.R.")
}
dir.create(out, showWarnings = FALSE, recursive = TRUE)
pairs_all <- read.csv(input, colClasses = c(SubID = "character"))
stopifnot(all(c("SubID", "id_converged", "no_converged", "identification_T75",
                "introspection_PSE", "review_fit") %in% names(pairs_all)),
          !anyNA(pairs_all$SubID), !anyDuplicated(pairs_all$SubID))
pairs_ok <- subset(pairs_all, id_converged & no_converged &
                     is.finite(identification_T75) & is.finite(introspection_PSE))

# ------------reference model and pilot parameters---------------
# The second task minus the first is positive when the introspection PSE is
# at higher noise. This is a mean individual difference, not a pooled gap.
fit_threshold <- function(t75, pse) {
  stopifnot(length(t75) == length(pse), length(t75) >= 3)
  tasks <- c("Identification", "Introspection")
  dat <- data.frame(SubID = factor(rep(seq_along(t75), 2)),
                    task = factor(rep(tasks, each = length(t75)), levels = tasks),
                    threshold = c(t75, pse))
  fit <- suppressMessages(lme4::lmer(threshold ~ task + (1 | SubID), dat, REML = TRUE))
  means <- emmeans::emmeans(fit, ~ task, lmer.df = "satterthwaite")
  test <- summary(emmeans::contrast(means, list(PSE_minus_T75 = c(-1, 1))),
                  infer = c(TRUE, TRUE), level = 0.95)
  stopifnot(is.finite(test$df), is.finite(test$p.value), fit@optinfo$conv$opt == 0)
  data.frame(pilot_n = length(t75), mean_T75 = mean(t75), gap = test$estimate,
             lower95 = test$lower.CL, upper95 = test$upper.CL,
             sd_person = sqrt(as.numeric(lme4::VarCorr(fit)$SubID)),
             sd_error = sigma(fit), singular = lme4::isSingular(fit),
             se = test$SE, df = test$df, p = test$p.value)
}

pilot <- rbind(
  data.frame(sample = "Converged pairs",
             with(pairs_ok, fit_threshold(identification_T75, introspection_PSE))),
  data.frame(sample = "Unflagged pairs",
             with(subset(pairs_ok, !review_fit),
                  fit_threshold(identification_T75, introspection_PSE)))
)

# ------------REML refit for complete two-task pairs---------------
# Each column is one study. This closed form applies ONLY to this balanced
# random-intercept LMM with common residual variance and two observations
# per person. It allows a large number of refits without iterative optimization.
#
# Rotating to (PSE +/- T75)/sqrt(2) gives independent Gaussian outcomes with
# variances sigma^2 + 2*tau^2 and sigma^2. Their sample variances are the
# unrestricted REML estimates. If the first is smaller, tau^2 is constrained
# to zero, so REML pools both variances. The Satterthwaite df for the contrast
# is N-1 in the interior and 2*(N-1) at zero. A plain paired t test would
# miss this boundary case. Check both cases against the R model below.
refit_pairs <- function(t75, pse) {
  n <- nrow(t75)
  col_var <- function(x) colSums((x - rep(colMeans(x), each = n))^2) / (n - 1)
  v_plus <- col_var(pse + t75) / 2
  v_minus <- col_var(pse - t75) / 2
  boundary <- v_plus <= v_minus
  residual_var <- ifelse(boundary, (v_plus + v_minus) / 2, v_minus)
  data.frame(gap = colMeans(pse - t75), se = sqrt(2 * residual_var / n),
             df = (n - 1) * (1 + boundary), singular = boundary)
}

# Verify the shortcut on independent examples at every requested N, including
# fits with zero participant variance. Stop if the reference test disagrees.
check_refit <- function(n, boundary) {
  x <- rnorm(n)
  y <- residuals(lm(rnorm(n) ~ x))
  t75 <- 0.25 + 0.06 * x
  pse <- 0.32 + 0.06 * (y + if (boundary) -0.5 * x else 0.5 * x)
  ref <- fit_threshold(t75, pse)
  fast <- refit_pairs(as.matrix(t75), as.matrix(pse))
  p <- 2 * pt(-abs(fast$gap / fast$se), fast$df)
  stopifnot(ref$singular == boundary, fast$singular == boundary,
            abs(ref$gap - fast$gap) < 1e-7, abs(ref$se - fast$se) < 1e-6,
            abs(ref$df - fast$df) < 0.01, abs(ref$p - p) < 1e-5)
}
set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion")
for (n in participant_n) for (boundary in c(FALSE, TRUE)) check_refit(n, boundary)

# ------------simulate new participants and test PSE minus T75---------------
# Use the same draws across assumed gaps within each sample and N. Adding
# a constant to all PSEs changes only the fixed contrast, leaving the REML
# variance estimates, SE and df unchanged. No pilot participant is resampled.
simulate_power <- function(par, n, cell_seed) {
  set.seed(cell_seed)
  gap <- gap_scales * par$gap
  detected <- integer(length(gap))
  singular <- 0L
  for (start in seq(1L, n_sim, by = 2500L)) {
    batch <- min(2500L, n_sim - start + 1L)
    draw <- function(sd) matrix(rnorm(n * batch, sd = sd), nrow = n)
    baseline <- par$mean_T75 + draw(par$sd_person)
    t75 <- baseline + draw(par$sd_error)
    pse_null <- baseline + draw(par$sd_error)
    fit <- refit_pairs(t75, pse_null)
    stopifnot(all(is.finite(fit$gap)), all(is.finite(fit$se)), all(fit$se > 0))
    singular <- singular + sum(fit$singular)
    critical <- qt(1 - alpha / 2, df = fit$df) * fit$se
    detected <- detected + vapply(gap, function(delta) {
      sum(abs(fit$gap + delta) > critical)
    }, integer(1))
  }
  ci <- vapply(detected, function(k) binom.test(k, n_sim)$conf.int, numeric(2))
  rate <- detected / n_sim
  data.frame(sample = par$sample, pilot_n = par$pilot_n, n_participants = n,
             gap_scale = gap_scales, assumed_gap = gap, alpha = alpha,
             n_sim = n_sim, n_significant = detected, rejection_rate = rate,
             lower95 = ci[1, ], upper95 = ci[2, ],
             mcse = sqrt(rate * (1 - rate) / n_sim),
             singular_rate = singular / n_sim, seed = cell_seed)
}

results <- do.call(rbind, lapply(seq_len(nrow(pilot)), function(i) {
  do.call(rbind, lapply(participant_n, function(n) {
    message(pilot$sample[i], ", N = ", n)
    simulate_power(pilot[i, ], n, seed + 1000L * i + n)
  }))
}))
power_summary <- subset(results, gap_scale > 0)
names(power_summary)[names(power_summary) == "rejection_rate"] <- "power"
main <- subset(power_summary, sample == "Converged pairs" & gap_scale == 1)
write.csv(pilot, file.path(out, "pilot_parameters.csv"), row.names = FALSE)
write.csv(power_summary, file.path(out, "power_summary.csv"), row.names = FALSE)
write.csv(subset(results, gap_scale == 0), file.path(out, "null_check.csv"), row.names = FALSE)
print(main[c("n_participants", "power", "lower95", "upper95", "singular_rate")],
      row.names = FALSE)

# ------------power curves and manuscript text---------------
library(ggplot2)
plot_data <- subset(power_summary, sample == "Converged pairs")
plot_data$scenario <- factor(plot_data$gap_scale, levels = c(1, 0.75, 0.50),
                             labels = c("Pilot gap", "75% of gap", "50% of gap"))
power_plot <- ggplot(plot_data, aes(n_participants, power, colour = scenario,
                                   shape = scenario)) +
  geom_hline(yintercept = 0.8, colour = "grey50", linetype = "dashed") +
  geom_line(linewidth = 0.85) +
  geom_errorbar(aes(ymin = lower95, ymax = upper95), width = 1.1) +
  geom_point(size = 2.6) +
  scale_colour_manual(values = c("#00578B", "#00836F", "#B34E12")) +
  scale_x_continuous(breaks = participant_n) +
  scale_y_continuous(breaks = seq(0, 1, 0.2), limits = c(0, 1),
                     labels = function(y) paste0(round(100 * y), "%")) +
  labs(x = "Participants with both thresholds", y = "Estimated power",
       colour = NULL, shape = NULL,
       title = "Detecting a mean difference between PSE and T75",
       subtitle = sprintf("Pilot gap = %.4f noise units across %d participants",
                          pilot$gap[1], pilot$pilot_n[1]),
       caption = sprintf(paste0("%s simulations per point. Two-sided test at alpha = %.2f. ",
                                "Dashed line at 80%%.\n95%% Monte Carlo intervals may be smaller than the symbols."),
                         format(n_sim, big.mark = ","), alpha)) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top", legend.justification = "left",
        panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        plot.title = element_text(face = "bold"), plot.caption = element_text(hjust = 0),
        plot.margin = margin(12, 16, 12, 12))
ggsave(file.path(out, "power_curves.png"), power_plot, width = 7.6, height = 5,
       dpi = 180, bg = "white")

pct <- function(p) sprintf("%.2f%%", 100 * p)
null <- subset(results, sample == "Converged pairs" & gap_scale == 0)
report <- c(
  "Suggested manuscript text", "",
  sprintf(paste0("We estimated power for a future study by simulating %s datasets ",
                 "per sample size under a Gaussian random-intercept model. ",
                 "We estimated the generating parameters by restricted maximum likelihood ",
                 "from %d participants with two converged psychometric fits. ",
                 "The assumed mean within-participant difference between the introspection ",
                 "threshold (50%% No) and the identification threshold (75%% correct) ",
                 "was %.4f noise units (participant SD = %.4f, residual SD = %.4f)."),
          format(n_sim, big.mark = ","), pilot$pilot_n[1], pilot$gap[1],
          pilot$sd_person[1], pilot$sd_error[1]),
  sprintf(paste0("For each simulated dataset, we refitted the model in closed form and ",
                 "tested the task contrast using a two-sided Satterthwaite t test ",
                 "(nominal alpha = %.2f). Estimated power was %s for %s analyzable ",
                 "participants, respectively. These projections are conditional on ",
                 "the assumed effect and variance components."),
          alpha, paste(pct(main$power), collapse = ", "), paste(participant_n, collapse = ", ")),
  "", "Simulation checks", "",
  "N    Power [95% Monte Carlo CI]     Null rejection    Zero random-intercept variance",
  sprintf("%2d   %7s [%7s, %7s]     %7s           %7s", participant_n,
          pct(main$power), pct(main$lower95), pct(main$upper95),
          pct(null$rejection_rate), pct(main$singular_rate)),
  "",
  "Exact binomial intervals quantify simulation error only. Pilot parameters are uncertain.",
  sprintf("The pilot 95%% confidence interval for the mean gap was [%.4f, %.4f].",
          pilot$lower95[1], pilot$upper95[1]),
  "The simulation starts with fitted thresholds. It does not regenerate trials, fit curves or model attrition.",
  "Zero random-intercept variance estimates were retained. Null rejection rates show the realized test size.",
  "Smaller gaps are sensitivity scenarios with unchanged variances. Unflagged pairs use a separate pilot fit.",
  "The projections do not establish that the current sample was adequately powered.",
  "Methodological reference: Kumle, Vo & Draschkow (2021). https://doi.org/10.3758/s13428-021-01546-0"
)
writeLines(report, file.path(out, "reporting_notes.txt"))
writeLines(c(paste("Pilot CSV MD5", tools::md5sum(input)), capture.output(sessionInfo())),
           file.path(out, "sessionInfo.txt"))
message("Saved power results to ", out)
