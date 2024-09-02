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


clinic_label <- dat |>
  select(clinic, clinic_id) |>
  distinct() |>
  arrange(clinic) |>
  rename(clinic_lab = clinic_id)

age_label <- dat |>
  select(agegrp, age) |>
  distinct() |>
  arrange(age) |>
  rename(age_lab = age) |>
  mutate(age_lab = fct_inorder(paste0(age_lab, "m")))

epoch_label <- dat |>
  select(epoch, date_vax_due) |>
  mutate(date_vaccine_due = as_date(date_vax_due)) |>
  summarise(min_date = min(date_vax_due), max_date = max(date_vax_due), .by = epoch) |>
  arrange(epoch) |>
  unite("epoch_lab", min_date, max_date, sep = " - ")


# Models ----
# ------------------
stanmod <- cmdstan_model(mod_path)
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
stanmod <- cmdstan_model(mod_path)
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
stanmod <- cmdstan_model(mod_path)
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
stanmod <- cmdstan_model(mod_path)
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



# Age-specific ----
# ------------------
stanmod <- cmdstan_model(file.path("stan", "primary", "automatic_lr_parent_age_model.stan"))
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
fit$save_object(file.path(out_mods, "primary-model-all-index-age.rds"))
saveRDS(standat_log, file.path(out_mods, "primary-model-all-index-age-data.rds"))

# Intervention-only age-specific ----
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
fit$save_object(file.path(out_mods, "primary-model-all-index-age-sens2.rds"))
saveRDS(standat_log_sens2, file.path(out_mods, "primary-model-all-index-age-sens2-data.rds"))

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
fit$save_object(file.path(out_mods, "primary-model-all-index-age-sens3.rds"))
saveRDS(standat_log_sens3, file.path(out_mods, "primary-model-all-index-age-sens3-data.rds"))

# Timing only age-specific model ----
fit <- stanmod$sample(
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
