# Purpose ----
# Fit the primary model as has historically been done in the middleware
# using the data as historically derived in the middleware


# Setup ----
library(tidyverse)
library(HRW)
library(qs)
library(cmdstanr)
library(posterior)

readRenviron(".env")
options(mc.cores = 4)
refit_model <- FALSE

out_path <- file.path("out", "middleware")
mod_path <- file.path("stan", "automatic_lr_model.stan")
if (!dir.exists(out_path)) dir.create(out_path)


# Functions ----
source(file.path("R", "middleware", "functions.R"))
source(file.path("R", "middleware", "trial_params.R"))


# Data ----
dat_pastdue <- qs::qread(file.path(Sys.getenv("AUTOMATIC_RDS"), "data-middleware.qs"))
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
  write_stan_json(standat_log, file.path(out_path, "primary-model-data.json"))
  stanmod <- cmdstan_model(mod_path)
  interim_seeds <- get_interim_seeds(interim = 18)
  fit <- stanmod$sample(
    data = standat_log,
    seed = as.integer(interim_seeds[2]),
    chains = 4,
    parallel_chains = 4,
    iter_warmup = 500,
    iter_sampling = 500,
    adapt_delta = 0.95,
    output_dir = out_path,
    output_basename = "primary-model"
  )
  fit$save_object(file.path(out_path, "primary-model.rds"))
} else {
  fit <- readRDS(file.path(out_path, "primary-model.rds"))
}
drws <- as_draws_rvars(fit$draws())


# Posterior predictive ----

posterior_predict <- function(drws) {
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

cf_prediction <- function(drws, arm) {
  eta <- with(drws, {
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

cf0 <- cf_prediction(drws, 1)
cf1 <- cf_prediction(drws, 2)
yppc <- posterior_predict(drws)
ppc_dat <- bind_cols(dat_log, tibble(yppc = yppc, yppc0 = cf0, yppc1 = cf1)) |>
  mutate(
    age = factor(age, labels = age_label$age_lab),
    clinic = factor(clinic, labels = clinic_label$clinic_lab),
    epoch = factor(epoch, label = epoch_label$epoch_lab)
  )

ppc_plot(ppc_dat, arm)
ppc_plot(ppc_dat, age)
ppc_plot(ppc_dat, epoch)
ppc_plot(ppc_dat, clinic)

ppc <- ppc_summary(ppc_dat, age, epoch)
ppc |>
  ggplot(aes(xdist = p_ppc, y = epoch)) +
  facet_wrap( ~ age) +
  stat_interval() +
  geom_point(aes(x = p), colour = "red", shape = 21, size = 3)

ppc <- ppc_summary(ppc_dat, arm, epoch)
ppc |>
  ggplot(aes(xdist = p_ppc, y = epoch)) +
  facet_wrap( ~ arm) +
  stat_interval() +
  geom_point(aes(x = p), colour = "red", shape = 21, size = 3)


# Exploratory ----

dat_pastdue |>
  count(epoch, age) |>
  mutate(p = n / sum(n), .by = epoch) |>
  ggplot(aes(epoch, p)) +
  geom_col(aes(fill = factor(age)))

dat_pastdue |>
  summarise(
    n = n(),
    y = sum(on_time),
    p = y / n,
    .by = c(epoch, age)
  ) |>
  ggplot(aes(epoch, p)) +
  facet_wrap( ~ age) +
  geom_point() +
  geom_smooth()
