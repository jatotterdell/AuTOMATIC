library(tidyverse)
library(HRW)
library(qs)
library(cmdstanr)
library(posterior)
library(mgcv)
library(splines2)

options(mc.cores = 12)
readRenviron(".env")
refit_model <- TRUE

out_figs <- file.path("out", "time-to-event", "figures")
out_tabs <- file.path("out", "time-to-event", "tables")
out_mods <- file.path("out", "time-to-event", "models")
mod_path <- file.path("stan", "middleware")

if (!dir.exists(out_figs)) dir.create(out_figs)
if (!dir.exists(out_tabs)) dir.create(out_tabs)
if (!dir.exists(out_mods)) dir.create(out_mods)


# Functions ----
source(file.path("R", "middleware", "functions.R"))
source(file.path("R", "middleware", "trial_params.R"))
source(file.path("R", "analyses", "primary", "shared.R"))


# Data ----
dat_all <- qread(file.path(Sys.getenv("AUTOMATIC_RDS"), "data-analysis.qs"))
dat_all <- left_join(dat_all, arm_labels, by = c("rand" = "randomisation_outcome"))

dat_all <- dat_all |>
  arrange(date_vax_due) |>
  mutate(
    id = seq_len(n()),
    parent = as.numeric(fct_inorder(parent_id)),
    agegrp = as.numeric(factor(age)),
    clinic = as.numeric(factor(clinic_id)),
    # epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% 28 + 1,
    # I've reduced epochs here due to sampling inefficiency
    epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% (28 * 4) + 1
  ) |>
  mutate(epoch = if_else(epoch > 10, 10, epoch))

dat_all_cc <- dat_all |>
  filter(rand_list_id %in% 1:3) |>
  arrange(date_vax_due) |>
  mutate(
    id = seq_len(n()),
    parent = as.numeric(fct_inorder(parent_id)),
    agegrp = as.numeric(factor(age)),
    clinic = as.numeric(factor(clinic_id)),
    # epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% 28 + 1,
    # I've reduced epochs here due to sampling inefficiency
    epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% (28 * 4) + 1
  ) |>
  mutate(epoch = if_else(epoch > 10, 10, epoch))

dat_index <- dat_all |>
  filter(vax_index) |>
  filter(row_number() == 1, .by = parent_id)

dat_index_cc <- dat_all_cc |>
  filter(vax_index) |>
  filter(row_number() == 1, .by = parent_id) |>
  filter(year(date_vax_due) < 2023)

tte_seq <- seq(-14, 28, 1)
tte_limit <- 28
tte_int <- c(-14, 0, 7)
tte_seq_id <- expand_grid(id = dat_all$id, time = tte_seq)
tte_seq_id_index <- expand_grid(id = dat_index$id, time = tte_seq)

dat_index_tte <- dat_index |>
  select(id, arm, control, framing, timing, agegrp, clinic, epoch, vax_rec_ot, tt_vax_cens) |>
  mutate(
    age = agegrp,
    event = vax_rec_ot,
    ttec = if_else(is.na(tt_vax_cens), tte_limit, pmin(tt_vax_cens, tte_limit))
  ) |>
  right_join(filter(tte_seq_id_index, time >= -14), by = "id") |>
  filter(time <= ttec) |>
  mutate(
    arm_active = case_when(
      arm == 0 ~ 0,
      arm %in% 1:4 & time >= -14 ~ 1,
      arm %in% 5:8 & time >= 0 ~ 1,
      arm %in% 9:12 & time >= 7 ~ 1,
      TRUE ~ 0
    ),
    y = as.integer(ttec == time) * event
  ) |>
  group_by(arm, arm_active, age, control, framing, timing, clinic, epoch, time) |>
  summarise(n = n(), y = sum(y), .groups = "drop")

dat_index_tte_any <- dat_index |>
  select(id, arm, control, framing, timing, agegrp, clinic, epoch, vax_rec_ot, tt_vax_cens) |>
  mutate(
    age = agegrp,
    event = vax_rec_ot,
    ttec = if_else(is.na(tt_vax_cens), tte_limit, pmin(tt_vax_cens, tte_limit))
  ) |>
  right_join(filter(tte_seq_id_index, time >= -14), by = "id") |>
  filter(time <= ttec) |>
  mutate(
    arm_active = case_when(
      arm == 0 ~ 0,
      arm %in% 1:4 & time >= -14 ~ 1,
      arm %in% 5:8 & time >= 0 ~ 1,
      arm %in% 9:12 & time >= 7 ~ 1,
      TRUE ~ 0
    ),
    y = as.integer(ttec == time) * event
  ) |>
  group_by(arm_active, age, clinic, epoch, time) |>
  summarise(n = n(), y = sum(y), .groups = "drop")

dat_index_tte_noframing <- dat_index |>
  select(id, arm, control, framing, timing, agegrp, clinic, epoch, vax_rec_ot, tt_vax_cens) |>
  mutate(
    age = agegrp,
    event = vax_rec_ot,
    ttec = if_else(is.na(tt_vax_cens), tte_limit, pmin(tt_vax_cens, tte_limit))
  ) |>
  right_join(filter(tte_seq_id_index, time >= -14), by = "id") |>
  filter(time <= ttec) |>
  mutate(
    arm_active = case_when(
      arm == 0 ~ 0,
      arm %in% 1:4 & time >= -14 ~ 1,
      arm %in% 5:8 & time >= 0 ~ 1,
      arm %in% 9:12 & time >= 7 ~ 1,
      TRUE ~ 0
    ),
    y = as.integer(ttec == time) * event
  ) |>
  group_by(arm_active, age, control, timing, clinic, epoch, time) |>
  summarise(n = n(), y = sum(y), .groups = "drop")



dat_index_tte_noepoch <- dat_index |>
  select(id, arm, control, framing, timing, agegrp, clinic, epoch, vax_rec_ot, tt_vax_cens) |>
  mutate(
    age = agegrp,
    event = vax_rec_ot,
    ttec = if_else(is.na(tt_vax_cens), tte_limit, pmin(tt_vax_cens, tte_limit))
  ) |>
  right_join(filter(tte_seq_id_index, time >= -14), by = "id") |>
  filter(time <= ttec) |>
  mutate(
    arm_active = case_when(
      arm == 0 ~ 0,
      arm %in% 1:4 & time >= -14 ~ 1,
      arm %in% 5:8 & time >= 0 ~ 1,
      arm %in% 9:12 & time >= 7 ~ 1,
      TRUE ~ 0
    ),
    y = as.integer(ttec == time) * event
  ) |>
  group_by(arm, arm_active, age, control, framing, timing, clinic, time) |>
  summarise(n = n(), y = sum(y), .groups = "drop")

dat_index_tte_noframing <- dat_index |>
  select(id, arm, control, framing, timing, agegrp, clinic, epoch, vax_rec_ot, tt_vax_cens) |>
  mutate(
    age = agegrp,
    event = vax_rec_ot,
    ttec = if_else(is.na(tt_vax_cens), tte_limit, pmin(tt_vax_cens, tte_limit))
  ) |>
  right_join(filter(tte_seq_id_index, time >= -14), by = "id") |>
  filter(time <= ttec) |>
  mutate(
    arm_active = case_when(
      arm == 0 ~ 0,
      arm %in% 1:4 & time >= -14 ~ 1,
      arm %in% 5:8 & time >= 0 ~ 1,
      arm %in% 9:12 & time >= 7 ~ 1,
      TRUE ~ 0
    ),
    y = as.integer(ttec == time) * event
  ) |>
  group_by(arm_active, age, control, timing, clinic, epoch, time) |>
  summarise(n = n(), y = sum(y), .groups = "drop")

dat_index_cc_tte <- dat_index_cc |>
  select(id, arm, control, framing, timing, agegrp, clinic, vax_rec_ot, tt_vax_cens) |>
  mutate(
    age = agegrp,
    event = vax_rec_ot,
    ttec = if_else(is.na(tt_vax_cens), tte_limit, pmin(tt_vax_cens, tte_limit))
  ) |>
  right_join(filter(tte_seq_id_index, time >= -14), by = "id") |>
  filter(time <= ttec) |>
  mutate(
    arm_active = case_when(
      arm == 0 ~ 0,
      arm %in% 1:4 & time >= -14 ~ 1,
      arm %in% 5:8 & time >= 0 ~ 1,
      arm %in% 9:12 & time >= 7 ~ 1,
      TRUE ~ 0
    ),
    y = as.integer(ttec == time) * event
  ) |>
  group_by(arm, arm_active, age, control, framing, timing, clinic, time) |>
  summarise(n = n(), y = sum(y), .groups = "drop")

dat_index_cc_tte_any <- dat_index_cc |>
  select(id, arm, control, framing, timing, agegrp, clinic, vax_rec_ot, tt_vax_cens) |>
  mutate(
    age = agegrp,
    event = vax_rec_ot,
    ttec = if_else(is.na(tt_vax_cens), tte_limit, pmin(tt_vax_cens, tte_limit))
  ) |>
  right_join(filter(tte_seq_id_index, time >= -14), by = "id") |>
  filter(time <= ttec) |>
  mutate(
    arm_active = case_when(
      arm == 0 ~ 0,
      arm %in% 1:4 & time >= -14 ~ 1,
      arm %in% 5:8 & time >= 0 ~ 1,
      arm %in% 9:12 & time >= 7 ~ 1,
      TRUE ~ 0
    ),
    y = as.integer(ttec == time) * event
  ) |>
  group_by(arm_active, age, control, clinic, time) |>
  summarise(n = n(), y = sum(y), .groups = "drop")

dat_index_cc_tte_noframing <- dat_index_cc |>
  select(id, arm, control, framing, timing, agegrp, clinic, vax_rec_ot, tt_vax_cens) |>
  mutate(
    age = agegrp,
    event = vax_rec_ot,
    ttec = if_else(is.na(tt_vax_cens), tte_limit, pmin(tt_vax_cens, tte_limit))
  ) |>
  right_join(filter(tte_seq_id_index, time >= -14), by = "id") |>
  filter(time <= ttec) |>
  mutate(
    arm_active = case_when(
      arm == 0 ~ 0,
      arm %in% 1:4 & time >= -14 ~ 1,
      arm %in% 5:8 & time >= 0 ~ 1,
      arm %in% 9:12 & time >= 7 ~ 1,
      TRUE ~ 0
    ),
    y = as.integer(ttec == time) * event
  ) |>
  group_by(arm_active, age, control, timing, clinic, time) |>
  summarise(n = n(), y = sum(y), .groups = "drop")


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

B <- bSpline(1:41, knots = c(11, 21, 31), intercept = FALSE)

# Model ----
make_model_3_data <- function(dat, tt_seq, k) {
  tt <- abs(min(tte_seq)) + 1
  timings <- get_intervention_map()$timing
  timings[1] <- 1

  # Intervention design matrix
  # These are time-varying, i.e.
  # we assume everyone is under "control"
  # until the time that their message was due
  # Currently, this does not allow for variation in the
  # due date, e.g. if assigned to timing = -14,
  # we don't account for cases where actual timing was -15, or -13.
  XtvtrtL <- lapply(
    1:13,
    function(i) {
      cbind(
        kronecker(tt_seq >= tte_int[timings[i]], get_design()$X[i, -1, drop = FALSE])
      )
    }
  )
  X <- do.call(rbind, lapply(seq_len(nrow(dat)), function(i) {
    XtvtrtL[[dat$arm[i] + 1]][dat$time[i] + tt, , drop = FALSE]
  }))

  # Smooth term, low-rank thin-plate spline
  sm <- smoothCon(s(t, k = k),
    data = data.frame(t = tt_seq),
    absorb.cons = TRUE,
    diagonal.penalty = TRUE,
    scale.penalty = TRUE,
    modCon = 3
  )[[1]]
  ss <- smooth2random(sm, "", type = 2)
  s <- ss$rand$Xr
  x <- ss$Xf

  # Age-specific intercept + linear term
  Wage <- diag(1, 6)
  WtvageL <- lapply(
    1:6,
    function(i) {
      cbind(
        kronecker(rep(1, length(tt_seq)), Wage[i, , drop = FALSE]),
        kronecker(x, Wage[i, , drop = FALSE])
      )
    }
  )
  W <- do.call(rbind, lapply(seq_len(nrow(dat)), function(i) {
    WtvageL[[dat$age[i]]][dat$time[i] + tt, , drop = FALSE]
  }))

  # Age-specific deviations from linearity terms
  ZtvagefullL <- lapply(1:6, function(i) colwise_mult2(WtvageL[[i]][, 1:6], s))
  Z <- do.call(rbind, lapply(seq_len(nrow(dat)), function(i) {
    ZtvagefullL[[dat$age[i]]][dat$time[i] + tt, , drop = FALSE]
  }))

  return(list(
    N = nrow(X),
    ncX = ncol(X),
    ncW = ncol(W),
    ncZ = ncol(Z),
    nsW = 6,
    S = ncol(s),
    N_clinics = max(dat$clinic),
    N_epochs = max(dat$epoch),
    y = dat$y,
    n = dat$n,
    X = X,
    W = W,
    Z = Z,
    Xdes = XtvtrtL,
    Wdes = WtvageL,
    Zdes = ZtvagefullL,
    clinic = dat$clinic,
    epoch = dat$epoch,
    s = s,
    sd_trt = rep(1, ncol(X)),
    sd_age = 10,
    sd_clinic = 1,
    sd_epoch = 1,
    sd_time = 10
  ))
}

make_model_data <- function(dat_tte, tt_seq, k, tt = 1) {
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
    WdesL[[dat_tte$age[i]]][dat_tte$time[i] + tt, , drop = FALSE]
  }))
  # Age-specific penalised terms
  ZdesL <- lapply(1:6, function(i) colwise_mult2(WdesL[[i]][, seq(1, 11, by = 2)], s))
  Z <- do.call(rbind, lapply(seq_len(nrow(dat_tte)), function(i) {
    ZdesL[[dat_tte$age[i]]][dat_tte$time[i] + tt, , drop = FALSE]
  }))

  # Arm-specific term
  Xdes <- rbind(0, diag(1, 12))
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
    XtvtrtL[[dat_tte$arm[i] + 1]][dat_tte$time[i] + tt, , drop = FALSE]
  }))

  return(list(
    N = nrow(X),
    ncX = ncol(X),
    ncW = ncol(W),
    ncZ = ncol(Z),
    nsW = 6,
    S = ncol(s),
    N_clinics = max(dat_tte$clinic),
    y = dat_tte$y,
    n = dat_tte$n,
    age = dat_tte$age,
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
    sd_time = 1
  ))
}

make_model_timing_shared_data <- function(dat_tte, tt_seq, k, tt = 1) {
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
  X <- do.call(rbind, lapply(seq_len(nrow(dat_tte)), function(i) {
    XtvtrtL[[dat_tte$timing[i] + 1]][dat_tte$time[i] + tt, , drop = FALSE]
  }))

  return(list(
    N = nrow(X),
    ncX = ncol(X),
    ncW = ncol(W),
    ncZ = ncol(Z),
    nsW = 6,
    S = ncol(s),
    N_clinics = max(dat_tte$clinic),
    y = dat_tte$y,
    n = dat_tte$n,
    age = dat_tte$age,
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
    sd_time = 1
  ))
}

make_model_all_shared_data <- function(dat_tte, tt_seq, k, tt = 1) {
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
  Xdes <- rbind(0, 1)
  X <- cbind(dat_tte$arm_active)

  return(list(
    N = nrow(X),
    ncX = ncol(X),
    ncW = ncol(W),
    ncZ = ncol(Z),
    nsW = 6,
    S = ncol(s),
    N_clinics = max(dat_tte$clinic),
    y = dat_tte$y,
    n = dat_tte$n,
    age = dat_tte$age,
    X = X,
    W = W,
    Z = Z,
    Xdes = Xdes,
    Wdes = Wdes,
    Zdes = s,
    clinic = dat_tte$clinic,
    s = s,
    sd_trt = 2.5,
    sd_age = 2.5,
    sd_clinic = 1,
    sd_time = 1
  ))
}

make_model_no_interaction_data <- function(dat_tte, tt_seq, k, tt = 1) {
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
    WdesL[[dat_tte$age[i]]][dat_tte$time[i] + tt, , drop = FALSE]
  }))
  # Age-specific penalised terms
  ZdesL <- lapply(1:6, function(i) colwise_mult2(WdesL[[i]][, seq(1, 11, by = 2)], s))
  Z <- do.call(rbind, lapply(seq_len(nrow(dat_tte)), function(i) {
    ZdesL[[dat_tte$age[i]]][dat_tte$time[i] + tt, , drop = FALSE]
  }))

  # Arm-specific term
  Xdes <- get_design()$Xfull[, 3:8]
  Xdes[, 4:6] <- get_design()$X[, 5:7]
  XtvtrtL <- lapply(
    1:13,
    function(i) {
      cbind(
        kronecker(tt_seq >= tte_int[timings[i]], Xdes[i, , drop = FALSE])
      )
    }
  )
  X <- do.call(rbind, lapply(seq_len(nrow(dat_tte)), function(i) {
    XtvtrtL[[dat_tte$arm[i] + 1]][dat_tte$time[i] + tt, , drop = FALSE]
  }))

  return(list(
    N = nrow(X),
    ncX = ncol(X),
    ncW = ncol(W),
    ncZ = ncol(Z),
    nsW = 6,
    S = ncol(s),
    N_clinics = max(dat_tte$clinic),
    y = dat_tte$y,
    n = dat_tte$n,
    age = dat_tte$age,
    X = X,
    W = W,
    Z = Z,
    Xdes = XtvtrtL,
    Wdes = Wdes,
    Zdes = s,
    clinic = dat_tte$clinic,
    s = s,
    sd_trt = c(rep(2.5, 3), rep(1, 3)),
    sd_age = 2.5,
    sd_clinic = 1,
    sd_time = 1
  ))
}

stanmod <- cmdstan_model(file.path("stan", "secondary", "secondary-tte-model-age.stan"))
stanmod2 <- cmdstan_model(file.path("stan", "secondary", "secondary-tte-model-age-prior-2.stan"))
stanmod_noepoch <- cmdstan_model(file.path("stan", "secondary", "secondary-tte-model-age-no-epoch.stan"))

dd_noepoch <- make_model_data(dat_index_tte_noepoch, tte_seq, 8, 15)
dd_noepoch <- dd_noepoch[!grepl("epoch", names(dd_noepoch))]

fit <- stanmod_noepoch$sample(
  data = dd_noepoch,
  seed = 98157,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 250,
  iter_sampling = 250,
  adapt_delta = 0.95,
  refresh = 10
)
fit$save_object(file.path(out_mods, "secondary-tte-model-age-specific-index-no-epoch.rds"))
saveRDS(dd_noepoch, file.path(out_mods, "secondary-tte-model-age-specific-index-no-epoch-data.rds"))

# Main secondary analysis

dd <- make_model_data(dat_index_tte, tte_seq, 8, 15)
dd$epoch <- dat_index_tte$epoch
dd$N_epochs <- 10
dd$sd_epoch <- 1

fit <- stanmod$sample(
  data = dd,
  seed = 98157,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 500,
  adapt_delta = 0.95,
  refresh = 10
)
fit$save_object(file.path(out_mods, "secondary-tte-model-age-specific-index.rds"))
saveRDS(dd, file.path(out_mods, "secondary-tte-model-age-specific-index-data.rds"))

# Any SMS
dd_shared <- make_model_all_shared_data(dat_index_tte_any, tte_seq, 8, 15)
dd_shared$epoch <- dat_index_tte_any$epoch
dd_shared$N_epochs <- max(dd_shared$epoch)
dd_shared$sd_epoch <- 1
fit <- stanmod$sample(
  data = dd_shared,
  seed = 98157,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 500,
  adapt_delta = 0.95,
  refresh = 10
)
fit$save_object(
  file.path(out_mods, "secondary-tte-model-age-specific-index-shared.rds")
)
saveRDS(
  dd_shared,
  file.path(out_mods, "secondary-tte-model-age-specific-index-shared-data.rds")
)

# Shared timing
dd_shared <- make_model_timing_shared_data(dat_index_tte_noframing, tte_seq, 8, 15)
dd_shared$sd_trt <- rep(2.5, 3)
dd_shared$epoch <- dat_index_tte_noframing$epoch
dd_shared$N_epochs <- max(dd_shared$epoch)
dd_shared$sd_epoch <- 1
fit <- stanmod$sample(
  data = dd_shared,
  seed = 98157,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 500,
  adapt_delta = 0.96,
  refresh = 10
)
fit$save_object(
  file.path(out_mods, "secondary-tte-model-age-specific-index-shared-framing.rds")
)
saveRDS(
  dd_shared,
  file.path(out_mods, "secondary-tte-model-age-specific-index-shared-framing-data.rds")
)

# No interaction
dd <- make_model_no_interaction_data(dat_index_tte, tte_seq, 8, 15)
dd$epoch <- dat_index_tte$epoch
dd$N_epochs <- 10
dd$sd_epoch <- 1
fit <- stanmod$sample(
  data = dd,
  seed = 98157,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 500,
  adapt_delta = 0.95,
  refresh = 10
)
fit$save_object(file.path(out_mods, "secondary-tte-model-age-specific-index-no-interaction.rds"))
saveRDS(dd, file.path(out_mods, "secondary-tte-model-age-specific-index-no-interaction-data.rds"))


# Age-specific effect ----
stanmod <- cmdstan_model(file.path("stan", "secondary", "secondary-tte-model-age-varying.stan"))
fit <- stanmod$sample(
  data = dd,
  seed = 98157,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 500,
  adapt_delta = 0.95,
  refresh = 10
)
fit$save_object(file.path(out_mods, "secondary-tte-model-age-specific-index-varying.rds"))
saveRDS(dd, file.path(out_mods, "secondary-tte-model-age-specific-index-varying-data.rds"))

# Age-specific timing-shared ----
dd <- make_model_timing_shared_data(dat_index_tte_noframing, tte_seq, 8, 15)
dd$epoch <- dat_index_tte_noframing$epoch
dd$N_epochs <- 10
dd$sd_epoch <- 1
fit <- stanmod$sample(
  data = dd,
  seed = 98157,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 250,
  iter_sampling = 250,
  adapt_delta = 0.95,
  refresh = 10
)
fit$save_object(file.path(out_mods, "secondary-tte-model-age-specific-index-varying-shared-framing.rds"))
saveRDS(dd, file.path(out_mods, "secondary-tte-model-age-specific-index-varying-shared-framing-data.rds"))


# Contemporaneous with control ----

# Any SMS
dd_shared_noepoch <- make_model_all_shared_data(dat_index_cc_tte_any, tte_seq, 8, 15)
fit <- stanmod_noepoch$sample(
  data = dd_shared_noepoch,
  seed = 98157,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 500,
  adapt_delta = 0.98,
  refresh = 10
)
fit$save_object(
  file.path(out_mods, "secondary-tte-model-age-specific-index-cc-no-epoch-shared.rds")
)
saveRDS(
  dd_shared_noepoch,
  file.path(out_mods, "secondary-tte-model-age-specific-index-cc-no-epoch-shared-data.rds")
)

# Shared timing
dd_shared_noepoch <- make_model_timing_shared_data(dat_index_cc_tte_noframing, tte_seq, 8, 15)
dd_shared_noepoch$sd_trt <- rep(2.5, 3)
dd_shared_noepoch$sd_time <- 1
fit <- stanmod_noepoch$sample(
  data = dd_shared_noepoch,
  seed = 98157,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 500,
  adapt_delta = 0.96,
  refresh = 10
)
fit$save_object(
  file.path(out_mods, "secondary-tte-model-age-specific-index-cc-no-epoch-shared-framing.rds")
)
saveRDS(
  dd_shared_noepoch,
  file.path(out_mods, "secondary-tte-model-age-specific-index-cc-no-epoch-shared-framing-data.rds")
)

# No interaction
dd_noepoch <- make_model_no_interaction_data(dat_index_cc_tte, tte_seq, 8, 15)
fit <- stanmod_noepoch$sample(
  data = dd_noepoch,
  seed = 98157,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 500,
  adapt_delta = 0.95,
  refresh = 10
)
fit$save_object(file.path(out_mods, "secondary-tte-model-age-specific-index-cc-no-epoch-no-interaction.rds"))
saveRDS(dd_noepoch, file.path(out_mods, "secondary-tte-model-age-specific-index-cc-no-epoch-no-interaction-data.rds"))


# Full model
dd_noepoch <- make_model_data(dat_index_cc_tte, tte_seq, 8, 15)
fit <- stanmod_noepoch$sample(
  data = dd_noepoch,
  seed = 98157,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 500,
  adapt_delta = 0.95,
  refresh = 10
)
fit$save_object(file.path(out_mods, "secondary-tte-model-age-specific-index-cc-no-epoch.rds"))
saveRDS(dd_noepoch, file.path(out_mods, "secondary-tte-model-age-specific-index-cc-no-epoch-data.rds"))
