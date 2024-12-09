# Purpose is to estimate time-varying effects (TVE) of messages under two possible models:
# - discrete-time logistic-hazard where days are aggregated to a degree
# - continuous-time piecewise-constant hazard where days are aggregated to a degree
#
# I want to, using the same aggregation over days:
# - fit both the above without TVE
# - fit both of the above with TVE


# Setup ----
library(dplyr)
library(tidyr)
library(qs)
library(survival)
library(cmdstanr)
library(bayestestR)

readRenviron(".env")

options(mc.cores = 8)
options(brms.backend = "cmdstanr")

source(file.path("R", "middleware", "functions.R"))
source(file.path("R", "middleware", "trial_params.R"))
source(file.path("R", "analyses", "primary", "shared.R"))


# Data preperation ----
dat_all <- qread(file.path(Sys.getenv("AUTOMATIC_RDS"), "data-analysis.qs"))
dat_all <- left_join(dat_all, arm_labels, by = c("rand" = "randomisation_outcome"))

dat_index <- dat_all |>
  filter(vax_index_rand) |>
  filter(row_number() == 1, .by = parent_id) |>
  # filter(clinic_id != "TRT") |>
  select(
    parent_id, child_id, clinic_id, rand_list_id,
    date_vax_due, arm, timing, control, age,
    sms_time, tt_sms_snd_vax, tt_vax_cens, vax_rec_ot
  ) |>
  mutate(
    rand_id = factor(rand_list_id, levels = max(rand_list_id):min(rand_list_id)),
    clinic = as.numeric(factor(clinic_id)),
    epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% 56 + 1,
    age = as.numeric(factor(age)),
    e = if_else(!is.na(tt_vax_cens) & tt_vax_cens <= 28, 1, 0),
    y = if_else(is.na(tt_vax_cens), 28, tt_vax_cens)
  )

# Further discretise
brks <- c(-15, -8, -1, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 20, 28)
d_brks <- diff(brks)

datsplt <- survSplit(
  Surv(y, e) ~ .,
  data = dat_index,
  cut = brks[-1],
  zero = -15,
  episode = "interval"
) |>
  as_tibble() |>
  mutate(
    age = factor(age),
    arm_tv = factor(case_when(
      arm == 0 ~ 0,
      arm %in% 1:4 ~ arm,
      arm %in% 5:8 & tstart >= -1 ~ arm,
      arm %in% 9:12 & tstart >= 6 ~ arm,
      TRUE ~ 0
    )),
    tim_tv = factor(case_when(
      arm_tv == 0 ~ 0,
      arm_tv %in% 1:4 ~ 1,
      arm_tv %in% 5:8 ~ 2,
      arm_tv %in% 9:12 ~ 3,
      TRUE ~ 0
    )),
    tim_tv1 = if_else(tim_tv == 1, 1, 0),
    tim_tv2 = if_else(tim_tv == 2, 1, 0),
    tim_tv3 = if_else(tim_tv == 3, 1, 0),
    exposure = y - tstart,
    interval = factor(
      interval,
      labels = paste("(", brks[-length(brks)], ", ", brks[-1], "]", sep = "")
    )
  )

priors <- datsplt |>
  summarise(
    denom = sum(exposure),
    n = n(),
    numer = sum(e),
    .by = c(age, interval)
  ) |>
  mutate(a0 = numer / denom, b0 = 1) |>
  arrange(age, interval)
a0 <- priors |>
  select(age, interval, a0) |>
  pivot_wider(names_from = age, values_from = a0) |>
  select(-interval) |>
  as.matrix()

b_des <- outer(brks[-length(brks)], rep(c(-15, -1, 6), each = 4), ">=") * 1
b_des <- outer(brks[-length(brks)], c(-15, -1, 6), ">=") * 1

# Various model design matrices
Xdes_full <- rbind(0, kronecker(diag(1, 3), cbind(1, bayestestR::contr.equalprior(4))))
Xdes_noint <- rbind(0, cbind(kronecker(diag(1, 3), rep(1, 4)), kronecker(rep(1, 3), bayestestR::contr.equalprior(4))))
Xdes_shared <- rbind(0, kronecker(diag(1), rep(1, 12)))
Xdes_timing <- rbind(0, kronecker(diag(1, 3), rep(1, 4)))

Xfull <- Xdes_full[as.numeric(datsplt$arm_tv), ]
Xnoint <- Xdes_noint[as.numeric(datsplt$arm_tv), ]
Xshared <- Xdes_shared[as.numeric(datsplt$arm_tv), , drop = FALSE]
Xtiming <- Xdes_timing[as.numeric(datsplt$arm_tv), , drop = FALSE]

prepare_stan_dat <- function(datsplt, X) {
  n_age <- length(table(datsplt$age))
  list(
    N = nrow(X),
    K = ncol(X),
    J = length(brks) - 1,
    A = n_age,
    M_epoch = max(datsplt$epoch),
    M_site = max(datsplt$clinic),
    v = datsplt$e,
    X = X,
    interval = as.numeric(datsplt$interval),
    log_exposure = log(datsplt$exposure),
    age = datsplt$age,
    site = datsplt$clinic,
    epoch = datsplt$epoch,
    b_sd = rep(1, ncol(X)),
    b_des = b_des
  )
}

sdat <- prepare_stan_dat(datsplt, Xtiming)

# Continuous-time piecewise-constant-hazard ----
## No time-varying effect
# smod <- cmdstan_model(file.path("stan", "exploratory", "pwe-poisson.stan"))
# out_dir <- file.path("out", "time-to-event", "models", "exploratory-tve-2", "poisson")
# dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
# sfit <- smod$sample(
#   data = sdat,
#   chains = 8,
#   iter_warmup = 500,
#   iter_sampling = 625,
#   refresh = 10,
#   adapt_delta = 0.95,
#   seed = 27191,
#   output_dir = out_dir,
#   output_basename = "poisson"
# )

# ## Time-varying effect
# smod_tve <- cmdstan_model(file.path("stan", "exploratory", "pwe-poisson-tve.stan"))
# out_dir_tve <- file.path("out", "time-to-event", "models", "exploratory-tve-2", "tve-poisson")
# dir.create(out_dir_tve, recursive = TRUE, showWarnings = FALSE)
# sfit_tve <- smod_tve$sample(
#   data = sdat,
#   chains = 8,
#   iter_warmup = 500,
#   iter_sampling = 625,
#   refresh = 10,
#   adapt_delta = 0.9,
#   seed = 27191,
#   output_dir = out_dir_tve,
#   output_basename = "tve-poisson"
# )

# Discrete-time logistic-hazard ----

## No time-varying effect
smod_lh <- cmdstan_model(file.path("stan", "exploratory", "logistic-hazard.stan"))
out_dir_lh <- file.path("out", "time-to-event", "models", "exploratory-tve-2", "logistic")
dir.create(out_dir_lh, recursive = TRUE, showWarnings = FALSE)
sfit_lh <- smod_lh$sample(
  data = sdat,
  chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  refresh = 10,
  adapt_delta = 0.9,
  seed = 27191,
  output_dir = out_dir_lh,
  output_basename = "logistic"
)

## Time-varying effect
smod_lh_tve <- cmdstan_model(file.path("stan", "exploratory", "logistic-hazard-tve.stan"))
out_dir_tve <- file.path("out", "time-to-event", "models", "exploratory-tve-2", "tve-logistic")
dir.create(out_dir_tve, recursive = TRUE, showWarnings = FALSE)
sfit_lh_tve <- smod_lh_tve$sample(
  data = sdat,
  chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  refresh = 10,
  adapt_delta = 0.9,
  seed = 27191,
  output_dir = out_dir_tve,
  output_basename = "tve-logistic"
)

## Time-varying age effect
smod_lh_tve_age <- cmdstan_model(file.path("stan", "exploratory", "logistic-hazard-tve-age.stan"))
out_dir_tve_age <- file.path("out", "time-to-event", "models", "exploratory-tve-2", "tve-logistic-age")
dir.create(out_dir_tve_age, recursive = TRUE, showWarnings = FALSE)
sfit_lh_tve <- smod_lh_tve_age$sample(
  data = sdat,
  chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  refresh = 10,
  adapt_delta = 0.9,
  seed = 27191,
  output_dir = out_dir_tve_age,
  output_basename = "tve-logistic-age"
)


# ALL SMS ELIGIBLE OCCASIONS ----

dat_all <- dat_all |>
  filter(sms_eligible) |>
  select(
    parent_id, rand_id, child_id, clinic_id, rand_list_id,
    date_vax_due, arm, timing, control, age,
    sms_time, tt_sms_snd_vax, tt_vax_cens, vax_rec_ot
  ) |>
  mutate(
    rand_list_id = factor(rand_list_id, levels = max(rand_list_id):min(rand_list_id)),
    parent = as.numeric(factor(rand_id)),
    clinic = as.numeric(factor(clinic_id)),
    epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% 56 + 1,
    age = as.numeric(factor(age)),
    e = if_else(!is.na(tt_vax_cens) & tt_vax_cens <= 28, 1, 0),
    y = if_else(is.na(tt_vax_cens), 28, tt_vax_cens)
  )

# Further discretise
brks <- c(-15, -8, -1, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 20, 28)
d_brks <- diff(brks)

datsplt <- survSplit(
  Surv(y, e) ~ .,
  data = dat_all,
  cut = brks[-1],
  zero = -15,
  episode = "interval"
) |>
  as_tibble() |>
  mutate(
    age = factor(age),
    arm_tv = factor(case_when(
      arm == 0 ~ 0,
      arm %in% 1:4 ~ arm,
      arm %in% 5:8 & tstart >= -1 ~ arm,
      arm %in% 9:12 & tstart >= 6 ~ arm,
      TRUE ~ 0
    )),
    tim_tv = factor(case_when(
      arm_tv == 0 ~ 0,
      arm_tv %in% 1:4 ~ 1,
      arm_tv %in% 5:8 ~ 2,
      arm_tv %in% 9:12 ~ 3,
      TRUE ~ 0
    )),
    tim_tv1 = if_else(tim_tv == 1, 1, 0),
    tim_tv2 = if_else(tim_tv == 2, 1, 0),
    tim_tv3 = if_else(tim_tv == 3, 1, 0),
    exposure = y - tstart,
    interval = factor(
      interval,
      labels = paste("(", brks[-length(brks)], ", ", brks[-1], "]", sep = "")
    )
  )


b_des <- outer(brks[-length(brks)], rep(c(-15, -1, 6), each = 4), ">=") * 1
b_des <- outer(brks[-length(brks)], c(-15, -1, 6), ">=") * 1

# Various model design matrices
Xdes_full <- rbind(0, kronecker(diag(1, 3), cbind(1, bayestestR::contr.equalprior(4))))
Xdes_noint <- rbind(0, cbind(kronecker(diag(1, 3), rep(1, 4)), kronecker(rep(1, 3), bayestestR::contr.equalprior(4))))
Xdes_shared <- rbind(0, kronecker(diag(1), rep(1, 12)))
Xdes_timing <- rbind(0, kronecker(diag(1, 3), rep(1, 4)))

Xfull <- Xdes_full[as.numeric(datsplt$arm_tv), ]
Xnoint <- Xdes_noint[as.numeric(datsplt$arm_tv), ]
Xshared <- Xdes_shared[as.numeric(datsplt$arm_tv), , drop = FALSE]
Xtiming <- Xdes_timing[as.numeric(datsplt$arm_tv), , drop = FALSE]

prepare_stan_dat <- function(datsplt, X) {
  n_age <- length(table(datsplt$age))
  list(
    N = nrow(X),
    K = ncol(X),
    J = length(brks) - 1,
    A = n_age,
    M_epoch = max(datsplt$epoch),
    M_site = max(datsplt$clinic),
    M_parent = max(datsplt$parent),
    v = datsplt$e,
    X = X,
    interval = as.numeric(datsplt$interval),
    log_exposure = log(datsplt$exposure),
    age = datsplt$age,
    site = datsplt$clinic,
    epoch = datsplt$epoch,
    parent = datsplt$parent,
    b_sd = rep(1, ncol(X)),
    b_des = b_des
  )
}

sdat <- prepare_stan_dat(datsplt, Xtiming)

# Continuous-time piecewise-constant-hazard ----
## No time-varying effect
# smod <- cmdstan_model(file.path("stan", "exploratory", "pwe-poisson-parent.stan"))
# out_dir <- file.path("out", "time-to-event", "models", "exploratory-tve-2", "poisson-all")
# dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
# sfit <- smod$sample(
#   data = sdat,
#   chains = 8,
#   iter_warmup = 500,
#   iter_sampling = 625,
#   refresh = 10,
#   adapt_delta = 0.9,
#   seed = 27191,
#   output_dir = out_dir,
#   output_basename = "poisson-all"
# )

# ## Time-varying effect
# smod_tve <- cmdstan_model(file.path("stan", "exploratory", "pwe-poisson-tve-parent.stan"))
# out_dir_tve <- file.path("out", "time-to-event", "models", "exploratory-tve-2", "tve-poisson-all")
# dir.create(out_dir_tve, recursive = TRUE, showWarnings = FALSE)
# sfit_tve <- smod_tve$sample(
#   data = sdat,
#   chains = 8,
#   iter_warmup = 500,
#   iter_sampling = 625,
#   refresh = 10,
#   adapt_delta = 0.9,
#   seed = 27191,
#   output_dir = out_dir_tve,
#   output_basename = "tve-poisson-all"
# )

# Discrete-time logistic-hazard ----
## No time-varying effect
smod_lh <- cmdstan_model(file.path("stan", "exploratory", "logistic-hazard-parent.stan"))
out_dir_lh <- file.path("out", "time-to-event", "models", "exploratory-tve-2", "logistic-parent")
dir.create(out_dir_lh, recursive = TRUE, showWarnings = FALSE)
sfit_lh <- smod_lh$sample(
  data = sdat,
  chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  refresh = 10,
  adapt_delta = 0.95,
  seed = 27191,
  output_dir = out_dir_lh,
  output_basename = "logistic-parent"
)

## Time-varying effect
smod_lh_tve <- cmdstan_model(file.path("stan", "exploratory", "logistic-hazard-tve-parent.stan"))
out_dir_tve <- file.path("out", "time-to-event", "models", "exploratory-tve-2", "tve-logistic-parent")
dir.create(out_dir_tve, recursive = TRUE, showWarnings = FALSE)
sfit_lh_tve <- smod_lh_tve$sample(
  data = sdat,
  chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  refresh = 10,
  adapt_delta = 0.95,
  seed = 27191,
  output_dir = out_dir_tve,
  output_basename = "tve-logistic-parent"
)

## Time-varying age effect
smod_lh_tve_age <- cmdstan_model(file.path("stan", "exploratory", "logistic-hazard-tve-parent-age.stan"))
out_dir_tve_age <- file.path("out", "time-to-event", "models", "exploratory-tve-2", "tve-logistic-parent-age")
dir.create(out_dir_tve_age, recursive = TRUE, showWarnings = FALSE)
sfit_lh_tve <- smod_lh_tve_age$sample(
  data = sdat,
  chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  refresh = 10,
  adapt_delta = 0.9,
  seed = 27191,
  output_dir = out_dir_tve_age,
  output_basename = "tve-logistic-parent-age"
)
