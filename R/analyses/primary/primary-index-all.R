# Setup ----
library(tidyverse)
library(HRW)
library(qs)
library(cmdstanr)
library(posterior)

library(paletteer)
library(ggdist)
library(gt)
library(patchwork)

options(mc.cores = 8)
readRenviron(".env")
refit_model <- TRUE

out_figs <- file.path("out", "primary", "figures")
out_tabs <- file.path("out", "primary", "tables")
out_mods <- file.path("out", "primary", "models")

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
dat_all <- qread(file.path(Sys.getenv("AUTOMATIC_RDS"), "data-analysis.qs")) |>
  filter(sms_eligible)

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
  arrange(date_vax_due) |>
  mutate(
    id = seq_len(n()),
    rand = as.numeric(factor(rand_list_id)),
    parent = as.numeric(factor(rand_id)),
    agegrp = as.numeric(factor(age)),
    clinic = as.numeric(factor(clinic_id)),
    epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% 28 + 1,
    msg = 1 - ctrl
  ) |>
  mutate(epoch = if_else(epoch > 41, 41, epoch))

dat_log <- dat |>
  select(parent, arm, msg, control, framing, timing, agegrp, rand, clinic, epoch, vax_rec_ot) |>
  rename(age = agegrp) |>
  mutate(n = 1, y = vax_rec_ot)
standat_log <- make_stan_data_logistic(dat_log)
standat_log$M_parent <- length(unique(dat_log$parent))
standat_log$parent <- dat_log$parent

standat_log_sens2 <- make_stan_data_logistic_sens2(dat_log)
standat_log_sens2$M_parent <- length(unique(dat_log$parent))
standat_log_sens2$parent <- dat_log$parent

standat_log_sens3 <- make_stan_data_logistic_sens3(dat_log)
standat_log_sens3$M_parent <- length(unique(dat_log$parent))
standat_log_sens3$parent <- dat_log$parent

standat_log_sens4 <- make_stan_data_logistic_sens4(dat_log)
standat_log_sens4$M_parent <- length(unique(dat_log$parent))
standat_log_sens4$parent <- dat_log$parent

standat_log_sens5 <- make_stan_data_logistic_sens5(dat_log)
standat_log_sens5$M_parent <- length(unique(dat_log$parent))
standat_log_sens5$parent <- dat_log$parent

# Models ----
# ------------------
mod_path <- file.path("stan", "primary", "primary-model-all.stan")
stanmod <- cmdstan_model(mod_path)
age_mod_pth <- file.path("stan", "primary", "primary-model-all-age-varying.stan")
stanmod_age <- cmdstan_model(age_mod_pth)
rnd_mod_pth <- file.path("stan", "primary", "primary-model-all-rand.stan")
stanmod_rnd <- cmdstan_model(rnd_mod_pth)


# MAIN ANALYSES ----

# Full model ----
fit <- stanmod$sample(
  data = standat_log,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  adapt_delta = 0.97,
  refresh = 10
)
fit$save_object(file.path(out_mods, "primary-model-all-index.rds"))
saveRDS(standat_log, file.path(out_mods, "primary-model-all-index-data.rds"))

# Shared message effect model ----
fit <- stanmod$sample(
  data = standat_log_sens2,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  adapt_delta = 0.97,
  refresh = 10
)
fit$save_object(file.path(out_mods, "primary-model-all-index-sens2.rds"))
saveRDS(standat_log_sens2, file.path(out_mods, "primary-model-all-index-sens2-data.rds"))

# No interaction model ----
fit <- stanmod$sample(
  data = standat_log_sens3,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  adapt_delta = 0.97,
  refresh = 10
)
fit$save_object(file.path(out_mods, "primary-model-all-index-sens3.rds"))
saveRDS(standat_log_sens3, file.path(out_mods, "primary-model-all-index-sens3-data.rds"))

# Shared message timing effect model ----
fit <- stanmod$sample(
  data = standat_log_sens4,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  adapt_delta = 0.97
)
fit$save_object(file.path(out_mods, "primary-model-all-index-sens4.rds"))
saveRDS(standat_log_sens4, file.path(out_mods, "primary-model-all-index-sens4-data.rds"))

# Shared message framing effect model ----
fit <- stanmod$sample(
  data = standat_log_sens5,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  adapt_delta = 0.97,
  refresh = 10
)
fit$save_object(file.path(out_mods, "primary-model-all-index-sens5.rds"))
saveRDS(standat_log_sens5, file.path(out_mods, "primary-model-all-index-sens5-data.rds"))

# Primary but by randomisation cohort instead of epoch - contemporaneous with control ----
# Here, rather than "date of vaccination" calendar time, we just used the randomisation cohort, rand_list_id
standat_log_rnd <- standat_log
standat_log_rnd$epoch <- dat_log$rand
standat_log_rnd$M_epoch <- max(dat_log$rand)
fit <- stanmod_rnd$sample(
  data = standat_log_rnd,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  adapt_delta = 0.98
)
fit$save_object(file.path(out_mods, "primary-model-all-index-rand.rds"))
saveRDS(standat_log_rnd, file.path(out_mods, "primary-model-all-index-rand-data.rds"))


# AGE VARYING EFFECTS ----

# Age-varying treatment effect ----
fit <- stanmod_age$sample(
  data = standat_log,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  adapt_delta = 0.97,
  refresh = 10
)
fit$save_object(file.path(out_mods, "primary-model-all-index-age.rds"))
saveRDS(standat_log, file.path(out_mods, "primary-model-all-index-age-data.rds"))

# Age-varying shared message effect ----
fit <- stanmod_age$sample(
  data = standat_log_sens2,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  adapt_delta = 0.97,
  refresh = 10
)
fit$save_object(file.path(out_mods, "primary-model-all-index-age-sens2.rds"))
saveRDS(standat_log_sens2, file.path(out_mods, "primary-model-all-index-age-sens2-data.rds"))

# Age-varying no-interaction ----
fit <- stanmod_age$sample(
  data = standat_log_sens3,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  adapt_delta = 0.97,
  refresh = 10
)
fit$save_object(file.path(out_mods, "primary-model-all-index-age-sens3.rds"))
saveRDS(standat_log_sens3, file.path(out_mods, "primary-model-all-index-age-sens3-data.rds"))

# Age-varying shared timing effect ----
fit <- stanmod_age$sample(
  data = standat_log_sens4,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  adapt_delta = 0.97
)
fit$save_object(file.path(out_mods, "primary-model-all-index-age-sens4.rds"))
saveRDS(standat_log_sens4, file.path(out_mods, "primary-model-all-index-age-sens4-data.rds"))

# Age-varying shared framing effect ----
fit <- stanmod_age$sample(
  data = standat_log_sens5,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  adapt_delta = 0.97,
  refresh = 10
)
fit$save_object(file.path(out_mods, "primary-model-all-index-age-sens5.rds"))
saveRDS(standat_log_sens5, file.path(out_mods, "primary-model-all-index-age-sens5-data.rds"))


# CONTEMPORANEOUS WITH CONTROL ----

dat <- dat_all |>
  filter(rand_list_id %in% 1:3) |>
  arrange(date_vax_due) |>
  mutate(
    id = seq_len(n()),
    rand = as.numeric(factor(rand_list_id)),
    parent = as.numeric(factor(rand_id)),
    agegrp = as.numeric(factor(age)),
    clinic = as.numeric(factor(clinic_id)),
    epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% (2 * 28) + 1
  )

dat_log <- dat |>
  select(parent, arm, control, framing, timing, agegrp, clinic, epoch, rand, vax_rec_ot) |>
  rename(age = agegrp) |>
  mutate(n = 1, y = vax_rec_ot)
standat_log <- make_stan_data_logistic(dat_log)
standat_log$M_parent <- length(unique(dat_log$parent))
standat_log$parent <- dat_log$parent

standat_log_sens2 <- make_stan_data_logistic_sens2(dat_log)
standat_log_sens2$M_parent <- length(unique(dat_log$parent))
standat_log_sens2$parent <- dat_log$parent

standat_log_sens3 <- make_stan_data_logistic_sens3(dat_log)
standat_log_sens3$M_parent <- length(unique(dat_log$parent))
standat_log_sens3$parent <- dat_log$parent

standat_log_sens4 <- make_stan_data_logistic_sens4(dat_log)
standat_log_sens4$M_parent <- length(unique(dat_log$parent))
standat_log_sens4$parent <- dat_log$parent

standat_log_sens5 <- make_stan_data_logistic_sens5(dat_log)
standat_log_sens5$M_parent <- length(unique(dat_log$parent))
standat_log_sens5$parent <- dat_log$parent

# Full model - contemporaneous with control ----
fit <- stanmod$sample(
  data = standat_log,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  adapt_delta = 0.97,
  refresh = 10
)
fit$save_object(file.path(out_mods, "primary-model-all-index-cc.rds"))
saveRDS(standat_log, file.path(out_mods, "primary-model-all-index-cc-data.rds"))

# Shared message effect model ----
fit <- stanmod$sample(
  data = standat_log_sens2,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  adapt_delta = 0.97,
  refresh = 10
)
fit$save_object(file.path(out_mods, "primary-model-all-index-cc-sens2.rds"))
saveRDS(standat_log_sens2, file.path(out_mods, "primary-model-all-index-cc-sens2-data.rds"))

# No interaction model ----
fit <- stanmod$sample(
  data = standat_log_sens3,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  adapt_delta = 0.97,
  refresh = 10
)
fit$save_object(file.path(out_mods, "primary-model-all-index-cc-sens3.rds"))
saveRDS(standat_log_sens3, file.path(out_mods, "primary-model-all-index-cc-sens3-data.rds"))

# Shared message timing effect model ----
fit <- stanmod$sample(
  data = standat_log_sens4,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  adapt_delta = 0.97
)
fit$save_object(file.path(out_mods, "primary-model-all-index-cc-sens4.rds"))
saveRDS(standat_log_sens4, file.path(out_mods, "primary-model-all-index-cc-sens4-data.rds"))

# Shared message framing effect model ----
fit <- stanmod$sample(
  data = standat_log_sens5,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  adapt_delta = 0.97,
  refresh = 10
)
fit$save_object(file.path(out_mods, "primary-model-all-index-cc-sens5.rds"))
saveRDS(standat_log_sens5, file.path(out_mods, "primary-model-all-index-cc-sens5-data.rds"))

# CHECKS ----

## Variation in message effect by clinic ----

mod_path_clinic <- file.path("stan", "primary", "primary-model-all-clinic-varying.stan")
stanmod_clinic <- cmdstan_model(mod_path_clinic)
fit <- stanmod_clinic$sample(
  data = standat_log_sens2,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  adapt_delta = 0.97,
  refresh = 10
)
fit$save_object(file.path(out_mods, "primary-model-all-index-clinic.rds"))
saveRDS(standat_log_sens2, file.path(out_mods, "primary-model-all-index-clinic-data.rds"))
