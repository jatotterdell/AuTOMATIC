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
standat_log_sens5 <- make_stan_data_logistic_sens5(dat_log)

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
standat_log_cc_sens5 <- make_stan_data_logistic_sens5(dat_log_cc)


# Primary model ----
age_mod_pth <- file.path("stan", "primary", "automatic_lr_age_model.stan")
stanmod <- cmdstan_model(mod_path)
stanmod_age <- cmdstan_model(age_mod_pth)

fit <- stanmod$sample(
  data = standat_log,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 2500,
  adapt_delta = 0.98
)
fit$save_object(file.path(out_mods, "primary-model-first.rds"))
saveRDS(standat_log, file.path(out_mods, "primary-model-first-data.rds"))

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
saveRDS(standat_log_cc, file.path(out_mods, "primary-model-first-cc-data.rds"))

# Intervention only model ----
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
saveRDS(standat_log_sens2, file.path(out_mods, "primary-model-first-sens2-data.rds"))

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
saveRDS(standat_log_cc_sens2, file.path(out_mods, "primary-model-first-cc-sens2-data.rds"))

# No interaction model ----
fit <- stanmod$sample(
  data = standat_log_sens3,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 2500,
  adapt_delta = 0.97,
  refresh = 25
)
fit$save_object(file.path(out_mods, "primary-model-first-sens3.rds"))
saveRDS(standat_log_sens3, file.path(out_mods, "primary-model-first-sens3-data.rds"))

fit_cc <- stanmod$sample(
  data = standat_log_cc_sens3,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 2500,
  adapt_delta = 0.97,
  refresh = 25
)
fit_cc$save_object(file.path(out_mods, "primary-model-first-cc-sens3.rds"))
saveRDS(standat_log_cc_sens3, file.path(out_mods, "primary-model-first-cc-sens3-data.rds"))

# Timing only model ----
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
saveRDS(standat_log_sens4, file.path(out_mods, "primary-model-first-sens4-data.rds"))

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
saveRDS(standat_log_cc_sens4, file.path(out_mods, "primary-model-first-cc-sens4-data.rds"))

# Framing only model ----
fit <- stanmod$sample(
  data = standat_log_sens5,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 2500,
  adapt_delta = 0.97
)
fit$save_object(file.path(out_mods, "primary-model-first-sens5.rds"))
saveRDS(standat_log_sens5, file.path(out_mods, "primary-model-first-sens5-data.rds"))

fit_cc <- stanmod$sample(
  data = standat_log_cc_sens5,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 2500,
  adapt_delta = 0.98
)
fit_cc$save_object(file.path(out_mods, "primary-model-first-cc-sens5.rds"))
saveRDS(standat_log_cc_sens5, file.path(out_mods, "primary-model-first-cc-sens5-data.rds"))


# Age-varying treatment effect ----
fit <- stanmod_age$sample(
  data = standat_log,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 2500,
  adapt_delta = 0.97
)
fit$save_object(file.path(out_mods, "primary-model-first-age.rds"))
saveRDS(standat_log, file.path(out_mods, "primary-model-first-age-data.rds"))


# Age-varying no-interaction ----
fit <- stanmod_age$sample(
  data = standat_log_sens3,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 2500,
  adapt_delta = 0.97
)
fit$save_object(file.path(out_mods, "primary-model-first-age-sens3.rds"))
saveRDS(standat_log_sens3, file.path(out_mods, "primary-model-first-age-sens3-data.rds"))


# Age-varying shared treatment effect ----
fit <- stanmod_age$sample(
  data = standat_log_sens2,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 2500,
  adapt_delta = 0.97
)
fit$save_object(file.path(out_mods, "primary-model-first-age-sens2.rds"))
saveRDS(standat_log_sens2, file.path(out_mods, "primary-model-first-age-sens2-data.rds"))


# Age-varying timing-shared treatment effect ----
fit <- stanmod_age$sample(
  data = standat_log_sens4,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 2500,
  adapt_delta = 0.97
)
fit$save_object(file.path(out_mods, "primary-model-first-age-sens4.rds"))
saveRDS(standat_log_sens4, file.path(out_mods, "primary-model-first-age-sens4-data.rds"))


# Age-varying framing-shared treatment effect ----
fit <- stanmod_age$sample(
  data = standat_log_sens5,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 2500,
  adapt_delta = 0.97
)
fit$save_object(file.path(out_mods, "primary-model-first-age-sens5.rds"))
saveRDS(standat_log_sens5, file.path(out_mods, "primary-model-first-age-sens5-data.rds"))
