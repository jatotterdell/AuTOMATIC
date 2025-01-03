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
    epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% (2 * 28) + 1,
    age = as.numeric(factor(age)),
    e = if_else(!is.na(tt_vax_cens) & tt_vax_cens <= 28, 1, 0),
    y = if_else(is.na(tt_vax_cens), 28, tt_vax_cens)
  )

# Consider 7-day bins
brks <- c(-15, -8, -1, 6, 13, 20, 28)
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

smod_lh <- cmdstan_model(file.path("stan", "exploratory", "logistic-hazard.stan"))
smod_lh_tve <- cmdstan_model(file.path("stan", "exploratory", "logistic-hazard-tve.stan"))
smod_lh_tve_age <- cmdstan_model(file.path("stan", "exploratory", "logistic-hazard-tve-age.stan"))

# Discrete-time logistic-hazard ----

## No time-varying effect ----

### Timing effect ----

sdat <- prepare_stan_dat(datsplt, Xtiming)
out_dir_lh <- file.path("out", "time-to-event", "models", "exploratory-tve", "logistic")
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

### Full model ----

sdat <- prepare_stan_dat(datsplt, Xfull)
out_dir_lh <- file.path("out", "time-to-event", "models", "exploratory-tve", "logistic-full")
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
  output_basename = "logistic-full"
)

## Time-varying effect ----

### Timing effect ----

sdat <- prepare_stan_dat(datsplt, Xtiming)
out_dir_tve <- file.path("out", "time-to-event", "models", "exploratory-tve", "tve-logistic")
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

### Full model ----

sdat <- prepare_stan_dat(datsplt, Xfull)
sdat$b_des <- kronecker(b_des, cbind(1, 1, 1, 1))
out_dir_lh <- file.path("out", "time-to-event", "models", "exploratory-tve", "tve-logistic-full")
dir.create(out_dir_lh, recursive = TRUE, showWarnings = FALSE)
sfit_lh_tve <- smod_lh_tve$sample(
  data = sdat,
  chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  refresh = 10,
  adapt_delta = 0.9,
  seed = 27191,
  output_dir = out_dir_lh,
  output_basename = "tve-logistic-full"
)

## Age specific time-varying effect ----

### Timing effect ----

smod_lh_tve_age <- cmdstan_model(file.path("stan", "exploratory", "logistic-hazard-tve-age.stan"))
sdat <- prepare_stan_dat(datsplt, Xtiming)
out_dir_lh <- file.path("out", "time-to-event", "models", "exploratory-tve", "tve-logistic-age")
dir.create(out_dir_lh, recursive = TRUE, showWarnings = FALSE)
sfit_lh_tve <- smod_lh_tve_age$sample(
  data = sdat,
  chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  refresh = 10,
  adapt_delta = 0.9,
  seed = 27191,
  output_dir = out_dir_lh,
  output_basename = "tve-logistic-age"
)

### Full model ----

sdat <- prepare_stan_dat(datsplt, Xfull)
sdat$b_des <- kronecker(b_des, cbind(1, 1, 1, 1))
out_dir_lh <- file.path("out", "time-to-event", "models", "exploratory-tve", "tve-logistic-full-age")
dir.create(out_dir_lh, recursive = TRUE, showWarnings = FALSE)
sfit_lh_tve <- smod_lh_tve_age$sample(
  data = sdat,
  chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  refresh = 10,
  adapt_delta = 0.9,
  seed = 27191,
  output_dir = out_dir_lh,
  output_basename = "tve-logistic-full-age"
)



# ALL SMS ELIGIBLE OCCASIONS ----

dat_all_eligible <- dat_all |>
  filter(sms_eligible) |>
  select(
    parent_id, child_id, clinic_id, rand_id, rand_list_id,
    date_vax_due, arm, timing, control, age,
    sms_time, tt_sms_snd_vax, tt_vax_cens, vax_rec_ot
  ) |>
  mutate(
    rand_list_id = factor(rand_list_id, levels = max(rand_list_id):min(rand_list_id)),
    parent = as.numeric(factor(parent_id)),
    rand = as.numeric(factor(rand_id)),
    clinic = as.numeric(factor(clinic_id)),
    epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% (28 * 2) + 1,
    age = as.numeric(factor(age)),
    e = if_else(!is.na(tt_vax_cens) & tt_vax_cens <= 28, 1, 0),
    y = if_else(is.na(tt_vax_cens), 28, tt_vax_cens)
  )

datsplt <- survSplit(
  Surv(y, e) ~ .,
  data = dat_all_eligible,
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

smod_lh <- cmdstan_model(file.path("stan", "exploratory", "logistic-hazard-parent.stan"))
smod_lh_tve <- cmdstan_model(file.path("stan", "exploratory", "logistic-hazard-tve-parent.stan"))
smod_lh_tve_age <- cmdstan_model(file.path("stan", "exploratory", "logistic-hazard-tve-parent-age.stan"))

prepare_stan_dat <- function(datsplt, X) {
  n_age <- length(table(datsplt$age))
  list(
    N = nrow(X),
    K = ncol(X),
    J = length(brks) - 1,
    A = n_age,
    M_epoch = max(datsplt$epoch),
    M_site = max(datsplt$clinic),
    M_parent = max(datsplt$rand),
    v = datsplt$e,
    X = X,
    interval = as.numeric(datsplt$interval),
    log_exposure = log(datsplt$exposure),
    age = datsplt$age,
    site = datsplt$clinic,
    epoch = datsplt$epoch,
    parent = datsplt$rand,
    b_sd = rep(1, ncol(X)),
    b_des = b_des
  )
}

# Discrete-time logistic-hazard ----

## No time-varying effect ----

### Timing effect ----

sdat <- prepare_stan_dat(datsplt, Xtiming)
out_dir_lh <- file.path("out", "time-to-event", "models", "exploratory-tve", "logistic-parent")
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
  output_basename = "logistic-parent"
)
rm(sfit_lh)

### Full model ----

sdat <- prepare_stan_dat(datsplt, Xfull)
out_dir_lh <- file.path("out", "time-to-event", "models", "exploratory-tve", "logistic-parent-full")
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
  output_basename = "logistic-parent-full"
)

## Time-varying effect

### Timing effect ----

sdat <- prepare_stan_dat(datsplt, Xtiming)
out_dir_tve <- file.path("out", "time-to-event", "models", "exploratory-tve", "tve-logistic-parent")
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
  output_basename = "tve-logistic-parent"
)
rm(sfit_lh_tve)

### Full model ----

sdat <- prepare_stan_dat(datsplt, Xfull)
sdat$b_des <- kronecker(b_des, cbind(1, 1, 1, 1))
out_dir_lh <- file.path("out", "time-to-event", "models", "exploratory-tve", "tve-logistic-parent-full")
dir.create(out_dir_lh, recursive = TRUE, showWarnings = FALSE)
sfit_lh_tve <- smod_lh_tve$sample(
  data = sdat,
  chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  refresh = 10,
  adapt_delta = 0.9,
  seed = 27191,
  output_dir = out_dir_lh,
  output_basename = "tve-logistic-parent-full"
)

## Time-varying age-specific effect

### Timing effect ----

sdat <- prepare_stan_dat(datsplt, Xtiming)
out_dir_tve <- file.path("out", "time-to-event", "models", "exploratory-tve", "tve-logistic-parent-age")
dir.create(out_dir_tve, recursive = TRUE, showWarnings = FALSE)
sfit_lh_tve <- smod_lh_tve_age$sample(
  data = sdat,
  chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  refresh = 10,
  adapt_delta = 0.95,
  seed = 27191,
  output_dir = out_dir_tve,
  output_basename = "tve-logistic-parent-age"
)

### Full model ----

sdat <- prepare_stan_dat(datsplt, Xfull)
sdat$b_des <- kronecker(b_des, cbind(1, 1, 1, 1))
out_dir_lh <- file.path("out", "time-to-event", "models", "exploratory-tve", "tve-logistic-parent-full-age")
dir.create(out_dir_lh, recursive = TRUE, showWarnings = FALSE)
sfit_lh_tve <- smod_lh_tve_age$sample(
  data = sdat,
  chains = 8,
  iter_warmup = 500,
  iter_sampling = 625,
  refresh = 10,
  adapt_delta = 0.9,
  seed = 27191,
  output_dir = out_dir_lh,
  output_basename = "tve-logistic-parent-full-age"
)

# INDEX SMS ELIGIBLE OCCASIONS EXTENDED HORIZON ----

# brks <- c(-15, -8, -1, 6, 13, 20, 28, 35, 42, 49, 56, 61)
# d_brks <- diff(brks)

# dat_index <- dat_all |>
#   filter(vax_index_rand) |>
#   filter(row_number() == 1, .by = rand_id) |>
#   filter(age > 4) |>
#   # filter(clinic_id != "TRT") |>
#   select(
#     parent_id, child_id, clinic_id, rand_list_id,
#     date_vax_due, arm, timing, control, age,
#     sms_time, tt_sms_snd_vax, tt_vax_cens_ext
#   ) |>
#   mutate(
#     rand_id = factor(rand_list_id, levels = max(rand_list_id):min(rand_list_id)),
#     clinic = as.numeric(factor(clinic_id)),
#     epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% 56 + 1,
#     age = as.numeric(factor(age)),
#     e = if_else(!is.na(tt_vax_cens_ext) & tt_vax_cens_ext <= 61, 1, 0),
#     y = if_else(is.na(tt_vax_cens_ext), 61, pmin(61, tt_vax_cens_ext))
#   )
# datsplt <- survSplit(
#   Surv(y, e) ~ .,
#   data = dat_index,
#   cut = brks[-1],
#   zero = -15,
#   episode = "interval"
# ) |>
#   as_tibble() |>
#   mutate(
#     age = factor(age),
#     arm_tv = factor(case_when(
#       arm == 0 ~ 0,
#       arm %in% 1:4 ~ arm,
#       arm %in% 5:8 & tstart >= -1 ~ arm,
#       arm %in% 9:12 & tstart >= 6 ~ arm,
#       TRUE ~ 0
#     )),
#     tim_tv = factor(case_when(
#       arm_tv == 0 ~ 0,
#       arm_tv %in% 1:4 ~ 1,
#       arm_tv %in% 5:8 ~ 2,
#       arm_tv %in% 9:12 ~ 3,
#       TRUE ~ 0
#     )),
#     tim_tv1 = if_else(tim_tv == 1, 1, 0),
#     tim_tv2 = if_else(tim_tv == 2, 1, 0),
#     tim_tv3 = if_else(tim_tv == 3, 1, 0),
#     exposure = y - tstart,
#     interval = factor(
#       interval,
#       labels = paste("(", brks[-length(brks)], ", ", brks[-1], "]", sep = "")
#     )
#   )

# priors <- datsplt |>
#   summarise(
#     denom = sum(exposure),
#     n = n(),
#     numer = sum(e),
#     .by = c(age, interval)
#   ) |>
#   mutate(a0 = numer / denom, b0 = 1) |>
#   arrange(age, interval)
# a0 <- priors |>
#   select(age, interval, a0) |>
#   pivot_wider(names_from = age, values_from = a0) |>
#   select(-interval) |>
#   as.matrix()

# Xdes <- rbind(0, kronecker(diag(1, 3), rep(1, 4)))
# X <- Xdes[as.numeric(datsplt$arm_tv), ]
# b_des <- outer(brks[-length(brks)], c(-15, -1, 6), ">=") * 1

# sdat <- list(
#   N = nrow(X),
#   K = ncol(X),
#   J = nrow(a0),
#   A = ncol(a0),
#   M_epoch = max(datsplt$epoch),
#   M_site = max(datsplt$clinic),
#   v = datsplt$e,
#   X = X,
#   interval = as.numeric(datsplt$interval),
#   log_exposure = log(datsplt$exposure),
#   age = datsplt$age,
#   site = datsplt$clinic,
#   epoch = datsplt$epoch,
#   a0 = a0,
#   b0 = matrix(1, nrow(a0), ncol(a0)),
#   b_sd = rep(1, ncol(X)),
#   b_des = b_des
# )

# ## Time-varying effect
# smod_lh_tve <- cmdstan_model(file.path("stan", "exploratory", "logistic-hazard-tve-age.stan"))
# out_dir_tve <- file.path("out", "time-to-event", "models", "exploratory-tve", "tve-logistic-age-ext")
# dir.create(out_dir_tve, recursive = TRUE, showWarnings = FALSE)
# sfit_lh_tve <- smod_lh_tve$sample(
#   data = sdat,
#   chains = 8,
#   iter_warmup = 500,
#   iter_sampling = 625,
#   refresh = 10,
#   adapt_delta = 0.9,
#   seed = 27191,
#   output_dir = out_dir_tve,
#   output_basename = "tve-logistic-age-ext"
# )



# dat_all_tte <- dat_all |>
#   filter(sms_eligible) |>
#   select(
#     rand_id, parent_id, child_id, clinic_id, rand_list_id,
#     date_vax_due, arm, timing, control, age,
#     sms_time, tt_sms_snd_vax, tt_vax_cens_ext
#   ) |>
#   mutate(
#     rand = as.numeric(factor(rand_id)),
#     parent = as.numeric(factor(parent_id)),
#     clinic = as.numeric(factor(clinic_id)),
#     epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% 56 + 1,
#     age = as.numeric(factor(age)),
#     e = if_else(!is.na(tt_vax_cens_ext) & tt_vax_cens_ext <= 61, 1, 0),
#     y = if_else(is.na(tt_vax_cens_ext), 61, pmin(61, tt_vax_cens_ext))
#   )
# datsplt <- survSplit(
#   Surv(y, e) ~ .,
#   data = dat_all_tte,
#   cut = brks[-1],
#   zero = -15,
#   episode = "interval"
# ) |>
#   as_tibble() |>
#   mutate(
#     age = factor(age),
#     arm_tv = factor(case_when(
#       arm == 0 ~ 0,
#       arm %in% 1:4 ~ arm,
#       arm %in% 5:8 & tstart >= -1 ~ arm,
#       arm %in% 9:12 & tstart >= 6 ~ arm,
#       TRUE ~ 0
#     )),
#     tim_tv = factor(case_when(
#       arm_tv == 0 ~ 0,
#       arm_tv %in% 1:4 ~ 1,
#       arm_tv %in% 5:8 ~ 2,
#       arm_tv %in% 9:12 ~ 3,
#       TRUE ~ 0
#     )),
#     tim_tv1 = if_else(tim_tv == 1, 1, 0),
#     tim_tv2 = if_else(tim_tv == 2, 1, 0),
#     tim_tv3 = if_else(tim_tv == 3, 1, 0),
#     exposure = y - tstart,
#     interval = factor(
#       interval,
#       labels = paste("(", brks[-length(brks)], ", ", brks[-1], "]", sep = "")
#     )
#   )

# priors <- datsplt |>
#   summarise(
#     denom = sum(exposure),
#     n = n(),
#     numer = sum(e),
#     .by = c(age, interval)
#   ) |>
#   mutate(a0 = numer / denom, b0 = 1) |>
#   arrange(age, interval)
# a0 <- priors |>
#   select(age, interval, a0) |>
#   pivot_wider(names_from = age, values_from = a0) |>
#   select(-interval) |>
#   as.matrix()

# Xdes <- rbind(0, kronecker(diag(1, 3), rep(1, 4)))
# X <- Xdes[as.numeric(datsplt$arm_tv), ]
# b_des <- outer(brks[-length(brks)], c(-15, -1, 6), ">=") * 1
# sdat <- list(
#   N = nrow(X),
#   K = ncol(X),
#   J = nrow(a0),
#   A = ncol(a0),
#   M_epoch = max(datsplt$epoch),
#   M_site = max(datsplt$clinic),
#   M_parent = max(datsplt$rand),
#   v = datsplt$e,
#   X = X,
#   interval = as.numeric(datsplt$interval),
#   log_exposure = log(datsplt$exposure),
#   age = datsplt$age,
#   site = datsplt$clinic,
#   epoch = datsplt$epoch,
#   parent = datsplt$rand,
#   a0 = a0,
#   b0 = matrix(1, nrow(a0), ncol(a0)),
#   b_sd = rep(1, ncol(X)),
#   b_des = b_des
# )

# smod_lh_tve <- cmdstan_model(file.path("stan", "exploratory", "logistic-hazard-tve-parent-age.stan"))
# out_dir_tve <- file.path("out", "time-to-event", "models", "exploratory-tve", "tve-logistic-parent-age-ext")
# dir.create(out_dir_tve, recursive = TRUE, showWarnings = FALSE)
# sfit_lh_tve <- smod_lh_tve$sample(
#   data = sdat,
#   chains = 8,
#   iter_warmup = 500,
#   iter_sampling = 625,
#   refresh = 10,
#   adapt_delta = 0.9,
#   seed = 27191,
#   output_dir = out_dir_tve,
#   output_basename = "tve-logistic-parent-age-ext"
# )


# # TEMP ----
# drw <- as_draws_rvars(sfit_lh_tve$draws())
# rownames(drw$logit_lambda) <- levels(datsplt$interval)
# colnames(drw$logit_lambda) <- c(2, 4, 6, 12, 18, 48)
# drw$lambda <- rfun(plogis)(cbind(
#   drw$logit_lambda[, 1] + drw$logit_lambda[, 2],
#   drw$logit_lambda[, 2],
#   drw$logit_lambda[, 3:6] + drw$logit_lambda[, 2]
# ))
# rownames(drw$lambda) <- rownames(drw$logit_lambda)
# colnames(drw$lambda) <- colnames(drw$logit_lambda)

# tibble(
#   day = fct_inorder(rep(rownames(drw$lambda), ncol(drw$lambda))),
#   age = fct_inorder(rep(colnames(drw$lambda), each = nrow(drw$lambda))),
#   haz = c(drw$lambda)
# ) |>
#   mutate(vax = 1 - cumprod(1 - haz), .by = age) |>
#   ggplot(aes(day, ydist = vax)) +
#   facet_wrap(~age) +
#   stat_pointinterval()

# tibble(
#   day = fct_inorder(rep(rownames(drw$lambda), ncol(drw$lambda))),
#   age = fct_inorder(rep(colnames(drw$lambda), each = nrow(drw$lambda))),
#   post = c(drw$b[, , 1]),
#   tim_fac = "Day -14"
# ) |>
#   bind_rows(
#     tibble(
#       day = fct_inorder(rep(rownames(drw$lambda), ncol(drw$lambda))),
#       age = fct_inorder(rep(colnames(drw$lambda), each = nrow(drw$lambda))),
#       post = c(drw$b[, , 2]),
#       tim_fac = "Day 0"
#     )
#   ) |>
#   bind_rows(
#     tibble(
#       day = fct_inorder(rep(rownames(drw$lambda), ncol(drw$lambda))),
#       age = fct_inorder(rep(colnames(drw$lambda), each = nrow(drw$lambda))),
#       post = c(drw$b[, , 3]),
#       tim_fac = "Day 7"
#     )
#   ) |>
#   ggplot(aes(y = day, xdist = exp(post))) +
#   facet_grid(age ~ tim_fac) +
#   stat_pointinterval() +
#   scale_x_log10()


# pdat <- tibble(
#   day = fct_inorder(rep(rownames(drw$lambda), ncol(drw$lambda))),
#   age = fct_inorder(rep(colnames(drw$lambda), each = nrow(drw$lambda))),
#   haz = c(drw$lambda),
#   tim_fac = "None"
# ) |>
#   bind_rows(tibble(
#     day = fct_inorder(rep(rownames(drw$lambda), ncol(drw$lambda))),
#     age = fct_inorder(rep(colnames(drw$lambda), each = nrow(drw$lambda))),
#     haz = c(rfun(plogis)(rfun(qlogis)(drw$lambda) + drw$b[, , 1])),
#     tim_fac = "Day -14"
#   )) |>
#   bind_rows(tibble(
#     day = fct_inorder(rep(rownames(drw$lambda), ncol(drw$lambda))),
#     age = fct_inorder(rep(colnames(drw$lambda), each = nrow(drw$lambda))),
#     haz = c(rfun(plogis)(rfun(qlogis)(drw$lambda) + drw$b[, , 2])),
#     tim_fac = "Day 0"
#   )) |>
#   bind_rows(tibble(
#     day = fct_inorder(rep(rownames(drw$lambda), ncol(drw$lambda))),
#     age = fct_inorder(rep(colnames(drw$lambda), each = nrow(drw$lambda))),
#     haz = c(rfun(plogis)(rfun(qlogis)(drw$lambda) + drw$b[, , 3])),
#     tim_fac = "Day 7"
#   ))

# fig <- pdat |>
#   mutate(vax = 1 - cumprod(1 - haz), .by = c(tim_fac, age)) |>
#   mutate(vax_dif = vax - vax[1], .by = c(age, day)) |>
#   filter(tim_fac != "None") |>
#   ggplot(aes(x = day, ydist = vax_dif)) +
#   facet_grid(tim_fac ~ age) +
#   stat_pointinterval(point_size = 1.25, .width = 0.95) +
#   geom_hline(yintercept = 0, linetype = 2) +
#   scale_x_discrete("Day relative to due date (interval)") +
#   scale_y_continuous(
#     "Difference in proportion vaccinated\nby end of interval",
#     breaks = round(seq(-0.15, 0.2, by = 0.05), 2)
#   ) +
#   theme_bw(base_size = 10) +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.minor = element_blank())


# add_facet_labs <- function(p, labelT = "", labelR = "") {
#   g <- ggplotGrob(p)
#   # Get the positions of the strips in the gtable: t = top, l = left, ...
#   posR <- subset(g$layout, grepl("strip-r", name), select = t:r)
#   posT <- subset(g$layout, grepl("strip-t", name), select = t:r)
#   # Add a new column to the right of current right strips,
#   # and a new row on top of current top strips
#   if (nrow(posR) > 0) {
#     width <- g$widths[max(posR$r)]
#   } # width of current right strips
#   if (nrow(posT) > 0) {
#     height <- g$heights[min(posT$t)]
#   } # height of current top strips
#   if (nrow(posR) > 0) {
#     g <- gtable_add_cols(g, width, max(posR$r))
#   }
#   if (nrow(posT) > 0) {
#     g <- gtable_add_rows(g, height, min(posT$t) - 1)
#   }

#   # Construct the new strip grobs
#   if (nrow(posR) > 0) {
#     stripR <- gTree(name = "Strip_right", children = gList(
#       rectGrob(gp = gpar(col = "black", fill = "grey90")),
#       textGrob(labelR, rot = -90, gp = gpar(fontsize = 8.8, fontface = "bold", col = "grey10"))
#     ))
#   }
#   if (nrow(posT) > 0) {
#     stripT <- gTree(name = "Strip_top", children = gList(
#       rectGrob(gp = gpar(col = "black", fill = "grey90")),
#       textGrob(labelT, gp = gpar(fontsize = 8.8, fontface = "bold", col = "grey10"))
#     ))
#   }

#   # Position the grobs in the gtable
#   if (nrow(posR) > 0) {
#     g <- gtable_add_grob(g, stripR,
#       t = min(posR$t) + 1,
#       l = max(posR$r) + 1, b = max(posR$b) + 1, name = "strip-right"
#     )
#   }
#   if (nrow(posT) > 0) {
#     g <- gtable_add_grob(g, stripT,
#       t = min(posT$t),
#       l = min(posT$l), r = max(posT$r), name = "strip-top"
#     )
#   }

#   # Add small gaps between strips
#   if (nrow(posR) > 0) {
#     g <- gtable_add_cols(g, unit(1 / 5, "line"), max(posR$r))
#   }
#   if (nrow(posT) > 0) {
#     g <- gtable_add_rows(g, unit(1 / 5, "line"), min(posT$t))
#   }
#   return(g)
# }


# p <- grid.arrange(add_facet_labs(fig, "Vaccination age (months)", "Message timing"))

# ggsave(
#   file.path("presentation", "tve.png"),
#   grid.arrange(p),
#   dpi = 600,
#   height = 4,
#   width = 8
# )
