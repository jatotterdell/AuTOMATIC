# Setup ----
library(tidyverse)
library(HRW)
library(qs)
library(cmdstanr)
library(posterior)
library(mgcv)
library(HDInterval)
library(matrixStats)

options(mc.cores = 8)
readRenviron(".env")
refit_model <- TRUE

out_figs <- file.path("out", "time-to-event", "figures")
out_tabs <- file.path("out", "time-to-event", "tables")
out_mods <- file.path("out", "time-to-event", "models")
mod_path <- file.path("stan", "middleware")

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
dat_all <- left_join(dat_all, arm_labels, by = c("rand" = "randomisation_outcome")) |>
  filter(sms_eligible) |>
  arrange(date_vax_due) |>
  mutate(
    id = seq_len(n()),
    rand = as.numeric(factor(rand_list_id)),
    parent = as.numeric(factor(rand_id)),
    agegrp = as.numeric(factor(age)),
    clinic = as.numeric(factor(clinic_id)),
    epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% (4 * 28) + 1
  ) |>
  mutate(epoch = if_else(epoch > 10, 10, epoch))

tte_seq <- seq(-14, 28, 1)
tte_limit <- 28
tte_int <- c(-14, 0, 7)
tte_seq_id <- expand_grid(id = dat_all$id, time = tte_seq)

dat_all_tte <- dat_all |>
  select(id, parent, arm, control, framing, timing, agegrp, clinic, epoch, vax_rec_ot, tt_vax_cens) |>
  mutate(
    age = agegrp,
    event = vax_rec_ot,
    ttec = if_else(is.na(tt_vax_cens), tte_limit, pmin(tt_vax_cens, tte_limit))
  ) |>
  right_join(tte_seq_id, by = "id") |>
  filter(time <= ttec) |>
  mutate(
    arm_active = case_when(
      arm == 0 ~ 0,
      arm %in% 1:4 & time >= -14 ~ 1,
      arm %in% 5:8 & time >= 0 ~ 1,
      arm %in% 9:12 & time >= 7 ~ 1,
      TRUE ~ 0
    ),
    y = as.integer(ttec == time) * event,
    time2 = time + 15
  )

clinic_label <- dat_all |>
  select(clinic, clinic_id) |>
  distinct() |>
  arrange(clinic) |>
  rename(clinic_lab = clinic_id)

age_label <- dat_all |>
  select(agegrp, age) |>
  distinct() |>
  arrange(age) |>
  rename(age_lab = age) |>
  mutate(age_lab = fct_inorder(paste0(age_lab, "m")))

epoch_label <- dat_all |>
  select(epoch, date_vax_due) |>
  mutate(date_vaccine_due = as_date(date_vax_due)) |>
  summarise(min_date = min(date_vax_due), max_date = max(date_vax_due), .by = epoch) |>
  arrange(epoch) |>
  unite("epoch_lab", min_date, max_date, sep = " - ")

# Model sampling ----
make_model_data <- function(dat_tte, tt_seq, k) {
  timings <- get_intervention_map()$timing
  timings[1] <- 1

  # Smooth term, low-rank thin-plate spline
  sm <- smoothCon(s(t, k = k),
    data = data.frame(t = tt_seq),
    absorb.cons = TRUE,
    diagonal.penalty = TRUE,
    scale.penalty = FALSE,
    modCon = 3
  )[[1]]
  ss <- smooth2random(sm, "", type = 2)
  s <- ss$rand$Xr
  x <- ss$Xf

  # Age-specific intercept + linear term
  Wage <- diag(1, 6)
  Wdes <- cbind(1, x)
  WdesL <- lapply(
    1:6,
    function(i) {
      kronecker(Wage[i, , drop = FALSE], Wdes)
    }
  )
  W <- do.call(rbind, lapply(seq_len(nrow(dat_tte)), function(i) {
    WdesL[[dat_tte$age[i]]][dat_tte$time2[i], , drop = FALSE]
  }))
  # Age-specific penalised terms
  ZdesL <- lapply(1:6, function(i) colwise_mult2(WdesL[[i]][, seq(1, 11, by = 2)], s))
  Z <- do.call(rbind, lapply(seq_len(nrow(dat_tte)), function(i) {
    ZdesL[[dat_tte$age[i]]][dat_tte$time2[i], , drop = FALSE]
  }))

  # Arm-specific term
  # Xdes <- rbind(0, diag(1, 12))
  Xdes <- get_design()$X[, -1]
  XtvtrtL <- lapply(
    1:13,
    function(i) {
      cbind(
        kronecker(tt_seq >= tte_int[timings[i]], Xdes[i, , drop = FALSE])
      )
    }
  )
  X <- do.call(rbind, lapply(seq_len(nrow(dat_tte)), function(i) {
    XtvtrtL[[dat_tte$arm[i] + 1]][dat_tte$time2[i], , drop = FALSE]
  }))

  return(list(
    N = nrow(X),
    ncX = ncol(X),
    ncW = ncol(W),
    ncZ = ncol(Z),
    nsW = 6,
    S = ncol(s),
    N_clinics = max(dat_tte$clinic),
    N_parents = max(dat_tte$parent),
    y = dat_tte$y,
    age = dat_tte$age,
    parent = dat_tte$parent,
    epoch = dat_tte$epoch,
    X = X,
    W = W,
    Z = Z,
    Xdes = XtvtrtL,
    Wdes = Wdes,
    Zdes = s,
    clinic = dat_tte$clinic,
    s = s,
    sd_trt = rep(1, ncol(X)),
    sd_age = 2.5,
    sd_clinic = 1,
    sd_parent = 1,
    sd_time = 1
  ))
}

make_model_timing_only_data <- function(dat_tte, tt_seq, k) {
  timings <- c(1, 1, 2, 3)

  # Smooth term, low-rank thin-plate spline
  sm <- smoothCon(s(t, k = k),
    data = data.frame(t = tt_seq),
    absorb.cons = TRUE,
    diagonal.penalty = TRUE,
    scale.penalty = FALSE,
    modCon = 3
  )[[1]]
  ss <- smooth2random(sm, "", type = 2)
  s <- ss$rand$Xr
  x <- ss$Xf

  # Age-specific intercept + linear term
  Wage <- diag(1, 6)
  Wdes <- cbind(1, x)
  WdesL <- lapply(
    1:6,
    function(i) {
      kronecker(Wage[i, , drop = FALSE], Wdes)
    }
  )
  W <- do.call(rbind, lapply(seq_len(nrow(dat_tte)), function(i) {
    WdesL[[dat_tte$age[i]]][dat_tte$time2[i], , drop = FALSE]
  }))
  # Age-specific penalised terms
  ZdesL <- lapply(1:6, function(i) colwise_mult2(WdesL[[i]][, seq(1, 11, by = 2)], s))
  Z <- do.call(rbind, lapply(seq_len(nrow(dat_tte)), function(i) {
    ZdesL[[dat_tte$age[i]]][dat_tte$time2[i], , drop = FALSE]
  }))

  # Arm-specific term
  # Xdes <- rbind(0, diag(1, 12))
  Xdes <- rbind(0, diag(1, 3))
  XtvtrtL <- lapply(
    1:4,
    function(i) {
      cbind(
        kronecker(tt_seq >= tte_int[timings[i]], Xdes[i, , drop = FALSE])
      )
    }
  )
  X <- do.call(rbind, lapply(seq_len(nrow(dat_tte)), function(i) {
    XtvtrtL[[dat_tte$timing[i] + 1]][dat_tte$time2[i], , drop = FALSE]
  }))

  return(list(
    N = nrow(X),
    ncX = ncol(X),
    ncW = ncol(W),
    ncZ = ncol(Z),
    nsW = 6,
    S = ncol(s),
    N_clinics = max(dat_tte$clinic),
    N_parents = max(dat_tte$parent),
    y = dat_tte$y,
    age = dat_tte$age,
    parent = dat_tte$parent,
    epoch = dat_tte$epoch,
    X = X,
    W = W,
    Z = Z,
    Xdes = XtvtrtL,
    Wdes = Wdes,
    Zdes = s,
    clinic = dat_tte$clinic,
    s = s,
    sd_trt = rep(1, ncol(X)),
    sd_age = 2.5,
    sd_clinic = 1,
    sd_parent = 1,
    sd_time = 1
  ))
}


make_model_timing_shared_age_varying_effect_data <- function(dat_tte, tt_seq, k, tt = 1) {
  timings <- c(1, 1, 2, 3)

  # Smooth term, low-rank thin-plate spline
  sm <- smoothCon(s(t, k = k),
    data = data.frame(t = tt_seq),
    absorb.cons = TRUE,
    diagonal.penalty = TRUE,
    scale.penalty = FALSE,
    modCon = 3
  )[[1]]
  ss <- smooth2random(sm, "", type = 2)
  s <- ss$rand$Xr
  x <- ss$Xf

  # Age-specific intercept + linear term
  Wage <- diag(1, 6)
  Wdes <- cbind(1, x)
  WdesL <- lapply(
    1:6,
    function(i) {
      kronecker(Wage[i, , drop = FALSE], Wdes)
    }
  )
  W <- do.call(rbind, lapply(seq_len(nrow(dat_tte)), function(i) {
    WdesL[[dat_tte$age[i]]][dat_tte$time[i] + tt, , drop = FALSE]
  }))
  # Age-specific penalised terms
  ZdesL <- lapply(1:6, function(i) colwise_mult2(WdesL[[i]][, seq(1, 11, by = 2)], s))
  Z <- do.call(rbind, lapply(seq_len(nrow(dat_tte)), function(i) {
    ZdesL[[dat_tte$age[i]]][dat_tte$time[i] + tt, , drop = FALSE]
  }))

  # Arm-specific term
  Xdes <- rbind(0, diag(1, 3))
  XtvtrtL <- lapply(
    1:4,
    function(i) {
      cbind(
        kronecker(tt_seq >= tte_int[timings[i]], Xdes[i, , drop = FALSE])
      )
    }
  )
  # XWdes <- lapply(XtvtrtL, \(x) colwise_mult2(x, Wdes))
  XWdes <- lapply(XtvtrtL, \(x) lapply(WdesL, \(y) colwise_mult2(x, y)))
  # XZdes <- lapply(XtvtrtL, \(x) colwise_mult2(x, s))
  XZdes <- lapply(XtvtrtL, \(x) lapply(ZdesL, \(y) colwise_mult2(x, y)))


  # XW <- do.call(rbind, lapply(seq_len(nrow(dat_tte)), function(i) {
  #   XWdes[[dat_tte$timing[i] + 1]][dat_tte$time[i] + tt, , drop = FALSE]
  # }))
  XW <- do.call(rbind, lapply(seq_len(nrow(dat_tte)), function(i) {
    XWdes[[dat_tte$timing[i] + 1]][[dat_tte$age[i]]][dat_tte$time[i] + tt, , drop = FALSE]
  }))
  # XZ <- do.call(rbind, lapply(seq_len(nrow(dat_tte)), function(i) {
  #   XZdes[[dat_tte$timing[i] + 1]][dat_tte$time[i] + tt, , drop = FALSE]
  # }))
  XZ <- do.call(rbind, lapply(seq_len(nrow(dat_tte)), function(i) {
    XZdes[[dat_tte$timing[i] + 1]][[dat_tte$age[i]]][dat_tte$time[i] + tt, , drop = FALSE]
  }))

  return(list(
    N = nrow(XW),
    ncX = ncol(XW),
    ncW = ncol(W),
    ncZ = ncol(Z),
    ncXZ = ncol(XZ),
    nsW = 6,
    nsX = 18,
    S = ncol(s),
    N_clinics = max(dat_tte$clinic),
    N_epochs = max(dat_tte$epoch),
    N_parents = max(dat_tte$parent),
    y = dat_tte$y,
    age = dat_tte$age,
    epoch = dat_tte$epoch,
    parent = dat_tte$parent,
    X = XW,
    W = W,
    Z = Z,
    XZ = XZ,
    Xdes = XtvtrtL,
    Wdes = Wdes,
    Zdes = s,
    clinic = dat_tte$clinic,
    s = s,
    sd_trt = rep(1, ncol(XW)),
    sd_age = 2.5,
    sd_clinic = 1,
    sd_epoch = 1,
    sd_parent = 1,
    sd_time = 1
  ))
}

stanmod <- cmdstan_model(file.path("stan", "secondary", "tte-age-parent.stan"))
stanmod_tim <- cmdstan_model(file.path("stan", "secondary", "tte-age-time-varying-parent.stan"))


# dd_noepoch <- make_model_data(dat_all_tte, tte_seq, 8)
# dd <- make_model_data(dat_all_tte, tte_seq, 8)
# dd$N_epochs <- max(dat_all$epoch)
# dd$sd_epoch <- 1

# No epoch ----
# stanmod_noepoch <- cmdstan_model(file.path("stan", "secondary", "tte-age-parent-noepoch.stan"))
# fit <- stanmod_noepoch$sample(
#   data = dd_noepoch,
#   seed = 98157,
#   chains = 4,
#   parallel_chains = 4,
#   iter_warmup = 250,
#   iter_sampling = 250,
#   adapt_delta = 0.95,
#   refresh = 1
# )
# fit$save_object(file.path(out_mods, "secondary-tte-model-age-specific-index-all-no-epoch.rds"))
# saveRDS(dd_noepoch, file.path(out_mods, "secondary-tte-model-age-specific-index-all-no-epoch-data.rds"))

# # Primary ----
# out_dir <- file.path("out", "time-to-event", "models", "index-all-full")
# dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
# fit <- stanmod$sample(
#   data = dd,
#   seed = 98157,
#   chains = 8,
#   parallel_chains = 8,
#   iter_warmup = 500,
#   iter_sampling = 625,
#   adapt_delta = 0.95,
#   refresh = 1,
#   output_dir = out_dir,
#   output_basename = "index-all-full"
# )
# fit$save_object(file.path(out_dir, "index-all-full.rds"))
# fit$save_data_file(out_dir, "index-all-full-data", timestamp = FALSE, random = FALSE)
# saveRDS(dd, file.path(out_dir, "index-all-full-data.rds"))

## Timing only ----
# dd <- make_model_timing_only_data(dat_all_tte, tte_seq, 8)
# dd$N_epochs <- max(dd$epoch)
# dd$sd_epoch <- 1
# out_dir <- file.path("out", "time-to-event", "models", "index-all-timing")
# dir.create(out_dir, showWarnings = FALSE)
# fit <- stanmod$sample(
#   data = dd,
#   seed = 98157,
#   chains = 8,
#   parallel_chains = 8,
#   iter_warmup = 500,
#   iter_sampling = 625,
#   adapt_delta = 0.95,
#   refresh = 1,
#   output_dir = out_dir,
#   output_basename = "index-all-timing"
# )
# fit$save_object(file.path(out_dir, "index-all-timing.rds"))
# fit$save_data_file(out_dir, "index-all-timing-data", timestamp = FALSE, random = FALSE)
# saveRDS(dd, file.path(out_dir, "index-all-timing-data.rds"))


# # Age-specific effect ----
# stanmod <- cmdstan_model(file.path("stan", "secondary", "tte-age-parent-age-varying.stan"))
# fit <- stanmod$sample(
#   data = dd,
#   seed = 98157,
#   chains = 4,
#   parallel_chains = 4,
#   iter_warmup = 250,
#   iter_sampling = 250,
#   adapt_delta = 0.95,
#   refresh = 1
# )
# fit$save_output_files(file.path(out_mods, "tte-index-all-varying"))
# fit$save_metric_files(file.path(out_mods, "tte-index-all-varying"))
# fit$save_data_file(file.path(out_mods, "tte-index-all-varying"))
# fit$save_config_files(file.path(out_mods, "tte-index-all-varying"))
# fit$save_object(file.path(out_mods, "secondary-tte-model-age-specific-index-all-varying.rds"))
# saveRDS(dd, file.path(out_mods, "secondary-tte-model-age-specific-index-all-varying-data.rds"))

# Age-specific effect no epoch ----
# stanmod <- cmdstan_model(file.path("stan", "secondary", "tte-age-parent-age-varying-noepoch.stan"))
# dir.create(file.path(out_mods, "tte-index-all-varying-noepoch"), showWarnings = FALSE)
# fit <- stanmod$sample(
#   data = dd_noepoch,
#   output_dir = file.path(out_mods, "tte-index-all-varying-noepoch"),
#   seed = 98157,
#   chains = 8,
#   parallel_chains = 8,
#   iter_warmup = 500,
#   iter_sampling = 500,
#   adapt_delta = 0.95,
#   refresh = 1
# )

# Timing only age-specific model ----
# dd <- make_model_timing_only_data(dat_all_tte, tte_seq, 8)
# dd$N_epochs <- max(dd$epoch)
# dd$sd_epoch <- 1
# dir.create(file.path(out_mods, "tte-index-all-varying-timing-only"), showWarnings = FALSE)
# fit <- stanmod$sample(
#   data = dd,
#   output_dir = file.path(out_mods, "tte-index-all-varying-timing-only"),
#   seed = 98157,
#   chains = 8,
#   parallel_chains = 8,
#   iter_warmup = 500,
#   iter_sampling = 625,
#   adapt_delta = 0.95,
#   refresh = 1
# )
# fit$save_data_file(file.path(out_mods, "tte-index-all-varying-timing-only"))

# Age-specific time-varying model ----
dd <- make_model_timing_shared_age_varying_effect_data(dat_all_tte, tte_seq, 8, 15)
out_dir <- file.path(out_mods, "all-timing-time-age-varying")
dir.create(out_dir, showWarnings = FALSE)
fit <- stanmod_tim$sample(
  data = dd,
  output_dir = out_dir,
  output_basename = "all-timing-time-age-varying",
  seed = 98157,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 500,
  adapt_delta = 0.96,
  refresh = 1
)
fit$save_data_file(out_dir)
fit$save_object(
  file.path(out_dir, "secondary-tte-model-age-specific-all-shared-timing-time-age-varying.rds")
)
saveRDS(
  dd_shared,
  file.path(out_dir, "secondary-tte-model-age-specific-all-shared-timing-time-age-varying-data.rds")
)