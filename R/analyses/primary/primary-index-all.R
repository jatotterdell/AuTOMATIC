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
mod_path <- file.path("stan", "primary", "automatic_lr_parent_model.stan")
mod_path_no_parent <- file.path("stan", "primary", "automatic_lr_model.stan")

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
    parent = as.numeric(fct_inorder(parent_id)),
    agegrp = as.numeric(factor(age)),
    clinic = as.numeric(factor(clinic_id)),
    epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% 28 + 1
  ) |>
  mutate(epoch = if_else(epoch > 41, 41, epoch))

dat_log <- dat |>
  select(parent, arm, control, framing, timing, agegrp, clinic, epoch, vax_rec_ot) |>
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

stanmod <- cmdstan_model(mod_path)
stanmod_no_parent <- cmdstan_model(mod_path_no_parent)
stanmod_age <- cmdstan_model(file.path("stan", "primary", "automatic_lr_parent_age_model.stan"))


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


# Intervention only model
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


# No interaction model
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


# Timing only model ----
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


# Framing only model ----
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


# Pretend all are independent for comparison of reduction on variance
fit <- stanmod_no_parent$sample(
  data = standat_log,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  adapt_delta = 0.97,
  refresh = 10
)
fit$save_object(file.path(out_mods, "primary-model-all-index-independent.rds"))
saveRDS(standat_log, file.path(out_mods, "primary-model-all-index-independent-data.rds"))


# Age-specific ----
# ------------------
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

# Intervention-only age-specific ----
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

# No interaction model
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

# Timing only age-specific model ----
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

# Framing only age-specific model ----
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


# Restrict to only all parents randomised during the first 3 cohorts ----
dat <- dat_all |>
  filter(rand_list_id %in% 1:3) |>
  arrange(date_vax_due) |>
  mutate(
    id = seq_len(n()),
    parent = as.numeric(fct_inorder(parent_id)),
    agegrp = as.numeric(factor(age)),
    clinic = as.numeric(factor(clinic_id)),
    epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% (2*28) + 1
  )

dat_log <- dat |>
  select(parent, arm, control, framing, timing, agegrp, clinic, epoch, vax_rec_ot) |>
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

# Intervention only model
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

# No interaction model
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

# Timing only model ----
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

# Framing only model ----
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



# In the above, all models adjust for "epoch" which is a function of the calendar time of the
# scheduled vaccination date.
# The randomisation itself depends only on the calendar time of the first encounter for the parent.
# As a sensitivity check of the above, rather than adjust for calendar time of the scheduled vaccination
# here adjustment is made for the randomisation cohort.
pr <- prior(normal(0, 1), class = "b")
library(brms)
fit_brm <- brm(
  vax_rec_ot ~ I(1 - control) + factor(agegrp) + (1 | clinic_id) + (1 | parent_id) + factor(rand_list_id),
  data = dat,
  family = bernoulli(),
  refresh = 10,
  prior = pr
)
quantile(exp(do.call(c, as_draws_rvars(fit_brm)[2])), c(0.025, 0.5, 0.975))

fit_brm <- brm(
  vax_rec_ot ~ rand + factor(agegrp) + (1 | clinic_id) + (1 | parent_id) + factor(rand_list_id),
  data = dat,
  family = bernoulli(),
  refresh = 10,
  prior = pr
)
quantile(exp(do.call(c, as_draws_rvars(fit_brm)[2:13])), c(0.025, 0.5, 0.975))
