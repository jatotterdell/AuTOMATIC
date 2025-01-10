library(tidyverse)
library(HRW)
library(qs)
library(cmdstanr)
library(posterior)
library(mgcv)
library(splines2)
library(survival)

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
dat_all_cc <- dat_all |>
  filter(rand_list_id %in% 1:3)
dat_index <- dat_all |>
  # filter(vax_index) |>
  filter(vax_index_rand) |>
  filter(row_number() == 1, .by = parent_id)
dat_index_cc <- dat_all_cc |>
  # filter(vax_index) |>
  filter(vax_index_rand) |>
  filter(row_number() == 1, .by = parent_id) |>
  filter(date_vax_due < as_date("2022-05-01"))

brks <- (-15:28)

dat_index <- dat_index |>
  select(
    parent_id, child_id, clinic_id, rand_list_id,
    date_vax_due, arm, timing, framing, control, age,
    sms_time, tt_sms_snd_vax, tt_vax_cens, vax_rec_ot
  ) |>
  mutate(
    id = seq_len(n()),
    rand_id = factor(rand_list_id, levels = max(rand_list_id):min(rand_list_id)),
    clinic = as.numeric(factor(clinic_id)),
    epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% (28 * 4) + 1,
    agegrp = as.numeric(factor(age)),
    e = if_else(!is.na(tt_vax_cens) & tt_vax_cens <= 28, 1, 0),
    y = if_else(is.na(tt_vax_cens), 28, tt_vax_cens)
  ) |>
  mutate(epoch = if_else(epoch > 10, 10, epoch))

dat_index_cc <- dat_index_cc |>
  select(
    parent_id, child_id, clinic_id, rand_list_id,
    date_vax_due, arm, timing, framing, control, age,
    sms_time, tt_sms_snd_vax, tt_vax_cens, vax_rec_ot
  ) |>
  mutate(
    id = seq_len(n()),
    rand_id = factor(rand_list_id, levels = max(rand_list_id):min(rand_list_id)),
    clinic = as.numeric(factor(clinic_id)),
    epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% (28 * 4) + 1,
    agegrp = as.numeric(factor(age)),
    e = if_else(!is.na(tt_vax_cens) & tt_vax_cens <= 28, 1, 0),
    y = if_else(is.na(tt_vax_cens), 28, tt_vax_cens)
  )

# make_split_dat <- function(dat) {
#   survSplit(
#     Surv(y, e) ~ .,
#     data = dat,
#     cut = brks[-1],
#     zero = -15,
#     episode = "interval"
#   ) |>
#     as_tibble() |>
#     mutate(
#       age = factor(age),
#       arm_tv = factor(case_when(
#         arm == 0 ~ 0,
#         arm %in% 1:4 ~ arm,
#         arm %in% 5:8 & tstart >= -1 ~ arm,
#         arm %in% 9:12 & tstart >= 6 ~ arm,
#         TRUE ~ 0
#       )),
#       msg_tv = factor(if_else(arm_tv != 0, 1, 0)),
#       tim_tv = factor(case_when(
#         arm_tv == 0 ~ 0,
#         arm_tv %in% 1:4 ~ 1,
#         arm_tv %in% 5:8 ~ 2,
#         arm_tv %in% 9:12 ~ 3,
#         TRUE ~ 0
#       )),
#       arm_tv_2 = factor(case_when(
#         arm == 0 ~ 0,
#         y >= tt_sms_snd_vax ~ arm,
#         TRUE ~ 0
#       )),
#       msg_tv_2 = factor(if_else(arm_tv_2 != 0, 1, 0)),
#       tim_tv1 = if_else(tim_tv == 1, 1, 0),
#       tim_tv2 = if_else(tim_tv == 2, 1, 0),
#       tim_tv3 = if_else(tim_tv == 3, 1, 0),
#       exposure = y - tstart,
#       interval = factor(
#         interval,
#         labels = paste("(", brks[-length(brks)], ", ", brks[-1], "]", sep = "")
#       )
#     )
# }

# s2rPred <- function(sm, re, data) {
#   ## Function to aid prediction from smooths represented as type==2
#   ## random effects. re must be the result of smooth2random(sm,...,type=2).
#   X <- PredictMat(sm, data) ## get prediction matrix for new data
#   ## transform to r.e. parameterization
#   if (!is.null(re$trans.U)) X <- X %*% re$trans.U
#   X <- t(t(X) * re$trans.D)
#   ## re-order columns according to random effect re-ordering...
#   X[, re$rind] <- X[, re$pen.ind != 0]
#   ## re-order penalization index in same way
#   pen.ind <- re$pen.ind
#   pen.ind[re$rind] <- pen.ind[pen.ind > 0]
#   ## start return object...
#   r <- list(rand = list(), Xf = X[, which(re$pen.ind == 0), drop = FALSE])
#   for (i in 1:length(re$rand)) { ## loop over random effect matrices
#     r$rand[[i]] <- X[, which(pen.ind == i), drop = FALSE]
#     attr(r$rand[[i]], "s.label") <- attr(re$rand[[i]], "s.label")
#   }
#   names(r$rand) <- names(re$rand)
#   r
# }

# dat_index_splt <- make_split_dat(dat_index)
# dat_index_cc_splt <- make_split_dat(dat_index_cc)

# dat_index_splt_1 <-  dat_index_splt |>
#   rename(time = y) |>
#   group_by(arm_tv, age, control, framing, timing, clinic, epoch, time) |>
#   summarise(n = n(), y = sum(e), .groups = "drop")

# # Setup treatment design
# Xdes <- rbind(0, kronecker(diag(1, 3), cbind(1, bayestestR::contr.equalprior(4))))
# Xdes <- get_design()$X[, -1]
# # Setup smooth design
# sm <- smoothCon(s(y, k = 8),
#   data = dat_index_cc_splt,
#   absorb.cons = TRUE,
# )[[1]]
# re <- smooth2random(sm, "", type = 2)
# Xr <- re$rand$Xr
# Xf <- re$Xf
# tmp <- s2rPred(sm, re, tibble(y = -14:28))
# # Unpenalised spline terms
# Wdes <- cbind(1, tmp$Xf)
# # Penalised terms
# Zdes <- tmp$rand$Xr

# # Full design matrices
# X <- Xdes[as.numeric(dat_index_splt$arm_tv), ]
# W <- kronecker(diag(1, 6), Wdes)
# W <- W[
#   (dat_index_splt$y + 15) + 43 * (as.numeric(dat_index_splt$age) - 1),
# ]
# Z <- kronecker(diag(1, 6), Zdes)
# Z <- Z[
#   (dat_index_splt$y + 15) + 43 * (as.numeric(dat_index_splt$age) - 1),
# ]

# sdat <- list(
#   N = nrow(dat_index_splt),
#   N_clinics = max(dat_index_splt$clinic),
#   N_epochs = max(dat_index_splt$epoch),
#   N_age = 6,
#   nrX = nrow(Xdes),
#   ncX = ncol(Xdes),
#   nrW = nrow(Wdes),
#   ncW = ncol(Wdes),
#   nrZ = nrow(Zdes),
#   ncZ = ncol(Zdes),
#   age = dat_index_splt$age,
#   trt = dat_index_splt$arm_tv,
#   tim = dat_index_splt$y + 15,
#   y = dat_index_splt$e,
#   clinic = dat_index_splt$clinic,
#   epoch = dat_index_splt$epoch,
#   X = Xdes,
#   W = Wdes,
#   Z = Zdes,
#   sd_trt = rep(1, 12),
#   sd_age = c(2.5, 1),
#   sd_time = 1,
#   sd_epoch = 1,
#   sd_clinic = 1
# )
# smod <- cmdstan_model(file.path("stan", "secondary", "tte-age-new.stan"))
# sfit <- smod$sample(data = sdat, iter_warmup = 200, iter_sampling = 200, chains = 1, refresh = 1, adapt_delta = 0.97)


tte_seq <- seq(-14, 28, 1)
tte_limit <- 28
tte_int <- c(-14, 0, 7)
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
  select(id, arm, control, framing, timing, agegrp, rand_list_id, clinic, vax_rec_ot, tt_vax_cens) |>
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
  group_by(arm, arm_active, age, control, rand_list_id, framing, timing, clinic, time) |>
  summarise(n = n(), y = sum(y), .groups = "drop")

dat_index_cc_tte_any <- dat_index_cc |>
  select(id, arm, control, framing, timing, agegrp, rand_list_id, clinic, vax_rec_ot, tt_vax_cens) |>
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
  group_by(arm_active, age, control, rand_list_id, clinic, time) |>
  summarise(n = n(), y = sum(y), .groups = "drop")

dat_index_cc_tte_noframing <- dat_index_cc |>
  select(id, arm, control, framing, timing, agegrp, rand_list_id, clinic, vax_rec_ot, tt_vax_cens) |>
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
  group_by(arm_active, age, control, rand_list_id, timing, clinic, time) |>
  summarise(n = n(), y = sum(y), .groups = "drop")


clinic_label <- dat_index |>
  select(clinic, clinic_id) |>
  distinct() |>
  arrange(clinic) |>
  rename(clinic_lab = clinic_id)

age_label <- dat_index |>
  select(agegrp, age) |>
  distinct() |>
  arrange(age) |>
  rename(age_lab = age) |>
  mutate(age_lab = fct_inorder(paste0(age_lab, "m")))

epoch_label <- dat_index |>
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

make_model_timing_shared_varying_effect_data <- function(dat_tte, tt_seq, k, tt = 1) {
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
  XWdes <- lapply(XtvtrtL, \(x) colwise_mult2(x, Wdes))
  XZdes <- lapply(XtvtrtL, \(x) colwise_mult2(x, s))

  XW <- do.call(rbind, lapply(seq_len(nrow(dat_tte)), function(i) {
    XWdes[[dat_tte$timing[i] + 1]][dat_tte$time[i] + tt, , drop = FALSE]
  }))
  XZ <- do.call(rbind, lapply(seq_len(nrow(dat_tte)), function(i) {
    XZdes[[dat_tte$timing[i] + 1]][dat_tte$time[i] + tt, , drop = FALSE]
  }))

  return(list(
    N = nrow(XW),
    ncX = ncol(XW),
    ncW = ncol(W),
    ncZ = ncol(Z),
    ncXZ = ncol(XZ),
    nsW = 6,
    nsX = 3,
    S = ncol(s),
    N_clinics = max(dat_tte$clinic),
    y = dat_tte$y,
    n = dat_tte$n,
    age = dat_tte$age,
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
    y = dat_tte$y,
    n = dat_tte$n,
    age = dat_tte$age,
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
    sd_time = 1
  ))
}

stanmod <- cmdstan_model(file.path("stan", "secondary", "secondary-tte-model-age.stan"))
stanmod_rnd <- cmdstan_model(file.path("stan", "secondary", "secondary-model-rand.stan"))
stanmod_age <- cmdstan_model(file.path("stan", "secondary", "secondary-tte-model-age-varying.stan"))

stanmod_tim <- cmdstan_model(file.path("stan", "secondary", "secondary-tte-model-age-time-varying.stan"))

# SECONDARY OUTCOME ----

## Full Model ----

# dd <- make_model_data(dat_index_tte, tte_seq, 8, 15)
# dd$epoch <- dat_index_tte$epoch
# dd$N_epochs <- max(dat_index_tte$epoch)
# dd$sd_epoch <- 1

# out_dir <- file.path("out", "time-to-event", "models", "index-full")
# dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
# fit <- stanmod$sample(
#   data = dd,
#   seed = 98157,
#   chains = 8,
#   parallel_chains = 8,
#   iter_warmup = 500,
#   iter_sampling = 500,
#   adapt_delta = 0.95,
#   refresh = 10,
#   output_dir = out_dir,
#   output_basename = "index-full"
# )
# fit$save_object(file.path(out_dir, "secondary-tte-model-age-specific-index.rds"))
# saveRDS(dd, file.path(out_dir, "secondary-tte-model-age-specific-index-data.rds"))

# # Shared effect model ----

# dd_shared <- make_model_all_shared_data(dat_index_tte_any, tte_seq, 8, 15)
# dd_shared$epoch <- dat_index_tte_any$epoch
# dd_shared$N_epochs <- max(dd_shared$epoch)
# dd_shared$sd_epoch <- 1

# out_dir <- file.path("out", "time-to-event", "models", "index-shared")
# dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
# fit <- stanmod$sample(
#   data = dd_shared,
#   seed = 98157,
#   chains = 8,
#   parallel_chains = 8,
#   iter_warmup = 500,
#   iter_sampling = 500,
#   adapt_delta = 0.95,
#   refresh = 10,
#   output_dir = out_dir,
#   output_basename = "index-shared"
# )
# fit$save_object(
#   file.path(out_dir, "secondary-tte-model-age-specific-index-shared.rds")
# )
# saveRDS(
#   dd_shared,
#   file.path(out_dir, "secondary-tte-model-age-specific-index-shared-data.rds")
# )

# # Shared timing effect ----

# dd_shared <- make_model_timing_shared_data(dat_index_tte_noframing, tte_seq, 8, 15)
# dd_shared$sd_trt <- rep(2.5, 3)
# dd_shared$epoch <- dat_index_tte_noframing$epoch
# dd_shared$N_epochs <- max(dd_shared$epoch)
# dd_shared$sd_epoch <- 1

# out_dir <- file.path("out", "time-to-event", "models", "index-timing")
# dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
# fit <- stanmod$sample(
#   data = dd_shared,
#   seed = 98157,
#   chains = 8,
#   parallel_chains = 8,
#   iter_warmup = 500,
#   iter_sampling = 500,
#   adapt_delta = 0.96,
#   refresh = 10,
#   output_dir = out_dir,
#   output_basename = "index-timing"
# )
# fit$save_object(
#   file.path(out_dir, "secondary-tte-model-age-specific-index-shared-timing.rds")
# )
# saveRDS(
#   dd_shared,
#   file.path(out_dir, "secondary-tte-model-age-specific-index-shared-timing-data.rds")
# )

# # No interaction ----
# dd <- make_model_no_interaction_data(dat_index_tte, tte_seq, 8, 15)
# dd$epoch <- dat_index_tte$epoch
# dd$N_epochs <- max(dat_index_tte$epoch)
# dd$sd_epoch <- 1

# out_dir <- file.path("out", "time-to-event", "models", "index-no-interaction")
# dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
# fit <- stanmod$sample(
#   data = dd,
#   seed = 98157,
#   chains = 8,
#   parallel_chains = 8,
#   iter_warmup = 500,
#   iter_sampling = 500,
#   adapt_delta = 0.95,
#   refresh = 10,
#   output_dir = out_dir,
#   output_basename = "index-no-interaction"
# )
# fit$save_object(file.path(out_dir, "secondary-tte-model-age-specific-index-no-interaction.rds"))
# saveRDS(dd, file.path(out_dir, "secondary-tte-model-age-specific-index-no-interaction-data.rds"))


# Age-specific effect ----

## Shared timing effect ----

dd_shared <- make_model_timing_shared_data(dat_index_tte_noframing, tte_seq, 8, 15)
dd_shared$sd_trt <- rep(2.5, 3)
dd_shared$epoch <- dat_index_tte_noframing$epoch
dd_shared$N_epochs <- max(dd_shared$epoch)
dd_shared$sd_epoch <- 1

out_dir <- file.path("out", "time-to-event", "models", "index-timing-age-varying")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
fit <- stanmod_age$sample(
  data = dd_shared,
  seed = 98157,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 500,
  adapt_delta = 0.96,
  refresh = 10,
  output_dir = out_dir,
  output_basename = "index-timing-age-varying"
)
fit$save_object(
  file.path(out_dir, "secondary-tte-model-age-specific-index-shared-timing-age-varying.rds")
)
saveRDS(
  dd_shared,
  file.path(out_dir, "secondary-tte-model-age-specific-index-shared-timing-age-varying-data.rds")
)

# Time varying effect ----

## Shared timing effect ----

dd_shared <- make_model_timing_shared_varying_effect_data(dat_index_tte_noframing, tte_seq, 8, 15)
dd_shared$sd_trt <- rep(2.5, 6)
dd_shared$epoch <- dat_index_tte_noframing$epoch
dd_shared$N_epochs <- max(dd_shared$epoch)
dd_shared$sd_epoch <- 1
out_dir <- file.path("out", "time-to-event", "models", "index-timing-time-varying")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
fit <- stanmod_tim$sample(
  data = dd_shared,
  seed = 98157,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 500,
  adapt_delta = 0.96,
  refresh = 10,
  output_dir = out_dir,
  output_basename = "index-timing-time-varying"
)
fit$save_object(
  file.path(out_dir, "secondary-tte-model-age-specific-index-shared-timing-time-varying.rds")
)
saveRDS(
  dd_shared,
  file.path(out_dir, "secondary-tte-model-age-specific-index-shared-timing-time-varying-data.rds")
)

# Age-specific Time varying effect ----

## Shared timing effect ----

dd_shared <- make_model_timing_shared_age_varying_effect_data(dat_index_tte_noframing, tte_seq, 8, 15)
dd_shared$sd_trt <- rep(2.5, 36)
dd_shared$epoch <- dat_index_tte_noframing$epoch
dd_shared$N_epochs <- max(dd_shared$epoch)
dd_shared$sd_epoch <- 1

out_dir <- file.path("out", "time-to-event", "models", "index-timing-time-age-varying")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
fit <- stanmod_tim$sample(
  data = dd_shared,
  seed = 98157,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 500,
  adapt_delta = 0.96,
  refresh = 10,
  output_dir = out_dir,
  output_basename = "index-timing-time-age-varying"
)
fit$save_object(
  file.path(out_dir, "secondary-tte-model-age-specific-index-shared-timing-time-age-varying.rds")
)
saveRDS(
  dd_shared,
  file.path(out_dir, "secondary-tte-model-age-specific-index-shared-timing-time-age-varying-data.rds")
)

# Contemporaneous with control ----

# Any effect ----
dd_shared_rnd <- make_model_all_shared_data(dat_index_cc_tte_any, tte_seq, 8, 15)
dd_shared_rnd$epoch <- dat_index_cc_tte_any$rand_list_id
dd_shared_rnd$N_epochs <- max(dat_index_cc_tte_any$rand_list_id)
dd_shared_rnd$sd_epoch <- 1
out_dir <- file.path("out", "time-to-event", "models", "index-shared-cc")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
fit <- stanmod_rnd$sample(
  data = dd_shared_rnd,
  seed = 98157,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 500,
  adapt_delta = 0.96,
  refresh = 10,
  output_dir = out_dir,
  output_basename = "index-shared-cc"
)
fit$save_object(
  file.path(out_dir, "secondary-tte-model-age-specific-index-cc-no-epoch-shared.rds")
)
saveRDS(
  dd_shared_rnd,
  file.path(out_dir, "secondary-tte-model-age-specific-index-cc-no-epoch-shared-data.rds")
)

## Shared timing effect ----
dd_shared_rnd <- make_model_timing_shared_data(dat_index_cc_tte_noframing, tte_seq, 8, 15)
dd_shared_rnd$sd_trt <- rep(2.5, 3)
dd_shared_rnd$sd_time <- 1
dd_shared_rnd$epoch <- dat_index_cc_tte_noframing$rand_list_id
dd_shared_rnd$N_epochs <- max(dat_index_cc_tte_noframing$rand_list_id)
dd_shared_rnd$sd_epoch <- 1
out_dir <- file.path("out", "time-to-event", "models", "index-timing-cc")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
fit <- stanmod_rnd$sample(
  data = dd_shared_rnd,
  seed = 98157,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 500,
  adapt_delta = 0.96,
  refresh = 10,
  output_dir = out_dir,
  output_basename = "index-timing-cc"
)
fit$save_object(
  file.path(out_dir, "secondary-tte-model-age-specific-index-cc-no-epoch-shared-timing.rds")
)
saveRDS(
  dd_shared_rnd,
  file.path(out_dir, "secondary-tte-model-age-specific-index-cc-no-epoch-shared-timing-data.rds")
)

## No interaction ----
dd_rnd <- make_model_no_interaction_data(dat_index_cc_tte, tte_seq, 8, 15)
dd_rnd$epoch <- dat_index_cc_tte$rand_list_id
dd_rnd$N_epochs <- max(dat_index_cc_tte$rand_list_id)
dd_rnd$sd_epoch <- 1
out_dir <- file.path("out", "time-to-event", "models", "index-no-interaction-cc")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
fit <- stanmod_rnd$sample(
  data = dd_rnd,
  seed = 98157,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 500,
  adapt_delta = 0.96,
  refresh = 10,
  output_dir = out_dir,
  output_basename = "index-no-interaction-cc"
)
fit$save_object(file.path(out_dir, "secondary-tte-model-age-specific-index-cc-no-epoch-no-interaction.rds"))
saveRDS(dd_rnd, file.path(out_dir, "secondary-tte-model-age-specific-index-cc-no-epoch-no-interaction-data.rds"))


## Full model ----
dd_rnd <- make_model_data(dat_index_cc_tte, tte_seq, 8, 15)
dd_rnd$epoch <- dat_index_cc_tte$rand_list_id
dd_rnd$N_epochs <- max(dat_index_cc_tte$rand_list_id)
dd_rnd$sd_epoch <- 1
out_dir <- file.path("out", "time-to-event", "models", "index-full-cc")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
fit <- stanmod_rnd$sample(
  data = dd_rnd,
  seed = 98157,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 500,
  adapt_delta = 0.96,
  refresh = 10,
  output_dir = out_dir,
  output_basename = "index-full-cc"
)
fit$save_object(file.path(out_dir, "secondary-tte-model-age-specific-index-cc-no-epoch.rds"))
saveRDS(dd_rnd, file.path(out_dir, "secondary-tte-model-age-specific-index-cc-no-epoch-data.rds"))
