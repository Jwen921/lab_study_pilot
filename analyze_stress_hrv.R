# Analysis: Which HRV metric tracks subjective stress best?
#
# Data: 30 bins of 60 s per participant (15-min team game). Subjective stress
# rated retrospectively 0-10 per bin. HRV metrics already quality-filtered, so
# the data are unbalanced (some participants/bins missing).
#
# Because observations are nested within participants, we do NOT pool all rows
# into a single correlation. Instead:
#   1. Per-participant correlations (Spearman + Pearson) for each metric.
#   2. Aggregate across participants with Fisher z.
#   3. Cross-check with a linear mixed model per metric.
#
# NOTE: the HRV columns are already standardized (z-like) values, so
# between-participant level differences are not the focus; correlations are
# computed within participant.

library(tidyverse)

hrv_metrics <- c("AVNN", "SDNN", "RMSSD", "pNN20", "pNN50")
min_bins    <- 10   # minimum complete pairs required per participant

dat <- read_csv("Team task_60s.csv", show_col_types = FALSE) |>
  rename(participant = `Participant Number`, bin = `Bin Index`, stress = `Subjective Stress`)

# ---- 1. Coverage -----------------------------------------------------------
cat("\n--- Complete pairs (bins with both HRV and stress) per participant ---\n")
coverage <- dat |>
  filter(complete.cases(select(dat, all_of(hrv_metrics)))) |>
  count(participant, name = "n_bins")
print(coverage)

# ---- 2. Per-participant correlations --------------------------------------
safe_cor <- function(x, y, method) {
  ok <- complete.cases(x, y)
  if (sum(ok) < min_bins || sd(x[ok]) == 0 || sd(y[ok]) == 0) return(NA_real_)
  cor(x[ok], y[ok], method = method)
}

cors <- dat |>
  group_by(participant) |>
  summarise(
    across(all_of(hrv_metrics), \(x) safe_cor(x, stress, "spearman"), .names = "{.col}_rho"),
    across(all_of(hrv_metrics), \(x) safe_cor(x, stress, "pearson"),  .names = "{.col}_r"),
    .groups = "drop"
  )

cat("\n--- Per-participant Spearman correlations (stress vs. each HRV metric) ---\n")
print(cors |> select(participant, ends_with("_rho")) |> mutate(across(where(is.numeric), round, 2)))

# ---- 3. Fisher-z aggregation ----------------------------------------------
fisher <- cors |>
  pivot_longer(-participant, names_to = "metric_raw", values_to = "est") |>
  mutate(
    metric  = str_remove(metric_raw, "_rho$|_r$"),
    method  = if_else(str_detect(metric_raw, "_rho$"), "Spearman", "Pearson")
  ) |>
  filter(!is.na(est)) |>
  group_by(metric, method) |>
  summarise(
    n_part  = n(),
    mean_r  = tanh(mean(atanh(est))),
    sd_r    = sd(atanh(est)),
    t_stat  = mean(atanh(est)) / (sd(atanh(est)) / sqrt(n())),
    df      = n_part - 1,
    p_value = 2 * pt(-abs(t_stat), df),
    .groups = "drop"
  ) |>
  arrange(method, desc(mean_r))

cat("\n--- Fisher-z aggregated across participants (positive r = HRV rises with stress) ---\n")
print(fisher |> mutate(across(where(is.numeric), \(x) round(x, 3))), n = 20)

# ---- 4. Cross-check: linear mixed models -----------------------------------
if (requireNamespace("lme4", quietly = TRUE)) {
  library(lme4)
  cat("\n--- Mixed models: stress ~ metric + (1 | participant) ---\n")
  mixed_res <- map_dfr(hrv_metrics, function(m) {
    d <- drop_na(dat, participant, stress, all_of(m))
    fit <- lmer(as.formula(paste("stress ~", m, "+ (1 | participant)")), data = d)
    s   <- summary(fit)$coefficients
    tibble(
      metric    = m,
      n_obs     = nrow(d),
      beta      = s[2, 1],
      se        = s[2, 2],
      t_stat    = s[2, 3],
      AIC       = AIC(fit)
    )
  })
  print(mixed_res |> mutate(across(where(is.numeric), \(x) round(x, 3))))

  # Random-slope model for the best candidate lets the slope vary by person
  cat("\nRandom-slope check (AVNN):\n")
  print(summary(lmer(stress ~ AVNN + (AVNN | participant), data = dat))$coefficients)
} else {
  message("lme4 not installed; skipping mixed-model cross-check.")
}
