# Purpose ----
# The control arm was dropped on 2021-12-17.
# Here the data is truncated to index vaccinations due within 28 days of this date.


# Setup ----
library(tidyverse)
library(HRW)
library(qs)
library(cmdstanr)
library(posterior)

options(mc.cores = 4)
refit_model <- FALSE

out_path <- file.path("out", "middleware")
mod_path <- file.path("stan", "automatic_lr_model.stan")
if (!dir.exists(out_path)) dir.create(out_path)


# Functions ----
source(file.path("R", "middleware", "functions.R"))
source(file.path("R", "middleware", "trial_params.R"))


# Data ----
dat_pastdue <- qs::qread(file.path(Sys.getenv("AUTOMATIC_RDS"), "data-middleware.qs")) |>
  filter(date_vaccine_due < as.Date("2021-12-18") + days(28)) |>
  mutate(epoch = epoch - 27)
dat_log <- get_logistic_regression_data(dat_pastdue)
standat_log <- make_stan_data_logistic(dat_log)

clinic_label <- dat_pastdue |>
  select(clinic, clinic_id) |>
  distinct() |>
  arrange(clinic) |>
  rename(clinic_lab = clinic_id)
age_label <- dat_pastdue |>
  select(age, current_eligible_vaccination) |>
  distinct() |>
  arrange(age) |>
  rename(age_lab = current_eligible_vaccination) |>
  mutate(age_lab = paste0(age_lab, "m"))
epoch_label <- dat_pastdue |>
  select(epoch, date_vaccine_due) |>
  mutate(date_vaccine_due = as_date(date_vaccine_due)) |>
  summarise(min_date = min(date_vaccine_due), max_date = max(date_vaccine_due), .by = epoch) |>
  arrange(epoch) |>
  unite("epoch_lab", min_date, max_date, sep = " - ")

# Model ----
if (refit_model) {
  write_stan_json(standat_log, file.path(out_path, "primary-model-truncated-data.json"))
  stanmod <- cmdstan_model(mod_path)
  interim_seeds <- get_interim_seeds(interim = 18)
  fit <- stanmod$sample(
    data = standat_log,
    seed = as.integer(interim_seeds[2]),
    chains = 8,
    parallel_chains = 8,
    iter_warmup = 500,
    iter_sampling = 2500,
    adapt_delta = 0.97
  )
  fit$save_object(file.path(out_path, "primary-model-truncated.rds"))
} else {
  fit <- readRDS(file.path(out_path, "primary-model-truncated.rds"))
}
drws <- as_draws_rvars(fit$draws())


# Posterior predictive ----

posterior_predict <- function(drws, ndrws = 500) {
  drws_sub <- resample_draws(drws, ndraws = ndrws)
  eta <- with(drws, {
    drop(
      standat_log$Xdes[standat_log$arm, ] %**% beta_trt +
        standat_log$Wdes[standat_log$age, ] %**% beta_age +
        gamma_clinic[standat_log$clinic] + gamma_epoch[standat_log$epoch]
    )
  })
  p <- rfun(plogis)(eta)
  yppc <- rfun(rbinom)(nrow(dat_log), standat_log$n, p)
  return(yppc)
}

cf_prediction <- function(drws, arm, ndrws = 500) {
  drws_sub <- resample_draws(drws, ndraws = ndrws)
  eta <- with(drws_sub, {
    drop(
      standat_log$Xdes[rep(arm, standat_log$N), ] %**% beta_trt +
        standat_log$Wdes[standat_log$age, ] %**% beta_age +
        gamma_clinic[standat_log$clinic] + gamma_epoch[standat_log$epoch]
    )
  })
  p <- rfun(plogis)(eta)
  yppc <- rfun(rbinom)(nrow(dat_log), standat_log$n, p)
  return(yppc)
}

ppc_summary <- function(dat, ...) {
  grp <- quos(...)
  ppc <- dat |>
    group_by(!!!grp) |>
    summarise(
      n = sum(n),
      y = sum(y),
      p = y / n,
      y_ppc = rvar_sum(yppc),
      p_ppc = y_ppc / n
    )
  return(ppc)
}

ppc_plot <- function(dat, var) {
  var <- enquo(var)
  ppc <- ppc_summary(dat, !!var)
  ppc |>
    ggplot(aes(xdist = p_ppc, y = !!var)) +
    stat_interval() +
    geom_point(aes(x = p), colour = "red", shape = 21, size = 3)
}

yppc <- posterior_predict(drws)
cf0 <- cf_prediction(drws, 1)
cf2 <- cf_prediction(drws, 3)
cf12 <- cf_prediction(drws, 13)

ppc_dat <- bind_cols(dat_log, tibble(yppc = yppc, cf0 = cf0, cf2 = cf2, cf12 = cf12)) |>
  mutate(
    control = factor(control, levels = c(0, 1), labels = c("Intervention", "Control")),
    age = factor(age, labels = age_label$age_lab),
    clinic = factor(clinic, labels = clinic_label$clinic_lab),
    epoch = factor(epoch, label = epoch_label$epoch_lab)
  )
ppc_plot(ppc_dat, arm)
ppc_plot(ppc_dat, age)
ppc_plot(ppc_dat, epoch)
ppc_plot(ppc_dat, clinic)

rvar_mean(cf12 - cf0)
