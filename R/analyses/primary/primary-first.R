# Setup ----
library(tidyverse)
library(HRW)
library(qs)
library(cmdstanr)
library(posterior)

options(mc.cores = 8)
readRenviron(".env")
refit_model <- TRUE

out_figs <- file.path("out", "primary", "figures")
out_tabs <- file.path("out", "primary", "tables")
out_mods <- file.path("out", "primary", "models")
mod_path <- file.path("stan", "primary", "automatic_lr_model.stan")

if (!dir.exists(out_figs)) dir.create(out_figs)
if (!dir.exists(out_tabs)) dir.create(out_tabs)
if (!dir.exists(out_mods)) dir.create(out_mods)

theme_set(
  theme_bw(
    base_size = 9,
    base_family = "Libertinus Serif"
  ) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(linewidth = 0.25),
      strip.background = element_rect(fill = "white")
    )
)


# Functions ----
source(file.path("R", "middleware", "functions.R"))
source(file.path("R", "middleware", "trial_params.R"))
source(file.path("R", "analyses", "primary", "shared.R"))


# Data ----
dat_all <- qread(file.path(Sys.getenv("AUTOMATIC_RDS"), "data-analysis.qs"))

arm_labels <- get_intervention_map() |>
  mutate(
    sms_time = case_when(
      timing == 1 ~ -14,
      timing == 2 ~ 0,
      timing == 3 ~ 7
    ),
    arm_fac = factor(arm),
    sms_fac = factor(control, levels = c(1, 0), labels = c("No SMS", "SMS")),
    tim_fac = factor(timing, labels = c("None", "-14 days", "0 days", "7 days")),
    frm_fac = factor(framing, labels = c("None", "Neutral", "Positive", "Negative", "Social benefit"))
  )

dat_all <- left_join(dat_all, arm_labels, by = c("rand" = "randomisation_outcome"))
dat <- dat_all |>
  filter(vax_first) |>
  # Some parents have duplicate "first" vaccines, presumably twins
  # just take one of them
  filter(row_number() == 1, .by = parent_id) |>
  arrange(date_vax_due) |>
  mutate(
    id = seq_len(n()),
    agegrp = as.numeric(factor(age)),
    clinic = as.numeric(factor(clinic_id)),
    epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% 28 + 1
  ) |>
  mutate(epoch = if_else(epoch > 41, 41, epoch))

dat_cc <- dat_all |>
  filter(vax_first, cc_vax == 1) |>
  filter(row_number() == 1, .by = parent_id) |>
  arrange(date_vax_due) |>
  mutate(
    id = seq_len(n()),
    agegrp = as.numeric(factor(age)),
    clinic = as.numeric(factor(clinic_id)),
    epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% 28 + 1
  ) |>
  mutate(epoch = if_else(epoch > 12, 12, epoch))

# dat_log <- dat |>
#   select(arm, control, framing, timing, agegrp, clinic, epoch, vax_rec_ot) |>
#   summarise(n = n(), y = sum(vax_rec_ot), .by = c(arm, control, framing, timing, agegrp, clinic, epoch)) |>
#   rename(age = agegrp)
dat_log <- dat |>
  select(arm, control, framing, timing, agegrp, clinic, epoch, vax_rec_ot) |>
  rename(y = vax_rec_ot, age = agegrp) |>
  mutate(n = 1)
standat_log <- make_stan_data_logistic(dat_log)
standat_log_sens2 <- make_stan_data_logistic_sens2(dat_log)
standat_log_sens3 <- make_stan_data_logistic_sens3(dat_log)
standat_log_sens4 <- make_stan_data_logistic_sens4(dat_log)

# dat_log_cc <- dat_cc |>
#   select(arm, control, framing, timing, agegrp, clinic, epoch, vax_rec_ot) |>
#   summarise(n = n(), y = sum(vax_rec_ot), .by = c(arm, control, framing, timing, agegrp, clinic, epoch)) |>
#   rename(age = agegrp)
dat_log_cc <- dat_cc |>
  select(arm, control, framing, timing, agegrp, clinic, epoch, vax_rec_ot) |>
  rename(y = vax_rec_ot, age = agegrp) |>
  mutate(n = 1)
standat_log_cc <- make_stan_data_logistic(dat_log_cc)
standat_log_cc_sens2 <- make_stan_data_logistic_sens2(dat_log_cc)
standat_log_cc_sens3 <- make_stan_data_logistic_sens3(dat_log_cc)
standat_log_cc_sens4 <- make_stan_data_logistic_sens4(dat_log_cc)

# Primary Model ----

library(lme4)
ff <- glmer(
  y ~ factor(arm) + factor(age, levels = c(2, 1, 3:6)) + (1 | clinic) + epoch,
  data = dat_log,
  family = binomial(),
  nAGQ = 10
)
ff_cc <- glmer(
  y ~ factor(arm) + factor(age) + (1 | clinic) + epoch,
  data = dat_log_cc,
  family = binomial()
)
ff <- glmer(
  y ~ factor(arm) + (1 | clinic) + epoch,
  data = dat_log |> filter(age != 1),
  family = binomial()
)
ff <- glmer(
  y ~ factor(control, levels = c(1, 0)) + (1 | clinic) + epoch,
  data = dat_log,
  family = binomial()
)


if (refit_model) {
  # Sanity check
  stanmod <- cmdstan_model(mod_path)
  standat_log_sanity <- standat_log
  standat_log_sanity$Xdes <- cbind(1, rbind(0, diag(1, 12)))
  standat_log_sanity$sd_trt <- rep(2.5, 13)
  fit <- stanmod$sample(
    data = standat_log_sanity,
    seed = 71245,
    chains = 8,
    parallel_chains = 8,
    iter_warmup = 500,
    iter_sampling = 500,
    adapt_delta = 0.97
  )
  fit$save_object(file.path(out_mods, "primary-model-first-sanity.rds"))


  stanmod <- cmdstan_model(mod_path)
  fit <- stanmod$sample(
    data = standat_log,
    seed = 71245,
    chains = 8,
    parallel_chains = 8,
    iter_warmup = 500,
    iter_sampling = 2500,
    adapt_delta = 0.97
  )
  fit$save_object(file.path(out_mods, "primary-model-first.rds"))

  fit_cc <- stanmod$sample(
    data = standat_log_cc,
    seed = 71245,
    chains = 8,
    parallel_chains = 8,
    iter_warmup = 500,
    iter_sampling = 2500,
    adapt_delta = 0.98
  )
  fit_cc$save_object(file.path(out_mods, "primary-model-first-cc.rds"))
}

# Intervention only model ----
if (refit_model) {
  stanmod <- cmdstan_model(mod_path)
  fit <- stanmod$sample(
    data = standat_log_sens2,
    seed = 71245,
    chains = 8,
    parallel_chains = 8,
    iter_warmup = 500,
    iter_sampling = 2500,
    adapt_delta = 0.97
  )
  fit$save_object(file.path(out_mods, "primary-model-first-sens2.rds"))

  fit_cc <- stanmod$sample(
    data = standat_log_cc_sens2,
    seed = 71245,
    chains = 8,
    parallel_chains = 8,
    iter_warmup = 500,
    iter_sampling = 2500,
    adapt_delta = 0.98
  )
  fit_cc$save_object(file.path(out_mods, "primary-model-first-cc-sens2.rds"))
}

# Timing shared model ----
if (refit_model) {
  stanmod <- cmdstan_model(mod_path)
  fit <- stanmod$sample(
    data = standat_log_sens4,
    seed = 71245,
    chains = 8,
    parallel_chains = 8,
    iter_warmup = 500,
    iter_sampling = 2500,
    adapt_delta = 0.97
  )
  fit$save_object(file.path(out_mods, "primary-model-first-sens4.rds"))

  fit_cc <- stanmod$sample(
    data = standat_log_cc_sens4,
    seed = 71245,
    chains = 8,
    parallel_chains = 8,
    iter_warmup = 500,
    iter_sampling = 2500,
    adapt_delta = 0.98
  )
  fit_cc$save_object(file.path(out_mods, "primary-model-first-cc-sens4.rds"))
}

# Age-varying treatment effect ----
if (refit_model) {
  age_mod_pth <- file.path("stan", "primary", "automatic_lr_age_model.stan")
  stanmod <- cmdstan_model(age_mod_pth)
  fit <- stanmod$sample(
    data = standat_log,
    seed = 71245,
    chains = 8,
    parallel_chains = 8,
    iter_warmup = 500,
    iter_sampling = 2500,
    adapt_delta = 0.97
  )
  fit$save_object(file.path(out_mods, "primary-model-first-age.rds"))

  fit_cc <- stanmod$sample(
    data = standat_log_cc,
    seed = 71245,
    chains = 8,
    parallel_chains = 8,
    iter_warmup = 500,
    iter_sampling = 2500,
    adapt_delta = 0.98
  )
  fit_cc$save_object(file.path(out_mods, "primary-model-first-cc-age.rds"))
}

# Age-varying shared treatment effect ----
if (refit_model) {
  age_mod_pth <- file.path("stan", "primary", "automatic_lr_age_model.stan")
  stanmod <- cmdstan_model(age_mod_pth)
  fit <- stanmod$sample(
    data = standat_log_sens2,
    seed = 71245,
    chains = 8,
    parallel_chains = 8,
    iter_warmup = 500,
    iter_sampling = 2500,
    adapt_delta = 0.97
  )
  fit$save_object(file.path(out_mods, "primary-model-first-age-sens2.rds"))
}

# Age-varying timing-shared treatment effect ----
if (refit_model) {
  age_mod_pth <- file.path("stan", "primary", "automatic_lr_age_model.stan")
  stanmod <- cmdstan_model(age_mod_pth)
  fit <- stanmod$sample(
    data = standat_log_sens4,
    seed = 71245,
    chains = 8,
    parallel_chains = 8,
    iter_warmup = 500,
    iter_sampling = 2500,
    adapt_delta = 0.97
  )
  fit$save_object(file.path(out_mods, "primary-model-first-age-sens4.rds"))
}
