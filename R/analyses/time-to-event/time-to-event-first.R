# Setup ----
library(tidyverse)
library(HRW)
library(qs)
library(cmdstanr)
library(posterior)
library(mgcv)
library(HDInterval)
library(matrixStats)

library(paletteer)
library(ggdist)
library(gt)
library(patchwork)

options(mc.cores = 4)
readRenviron(".env")
refit_model <- FALSE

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
    frm_fac = factor(framing, labels = c("None", "Positive", "Negative", "Neutral", "Social norms"))
  )

dat_all <- left_join(dat_all, arm_labels, by = c("rand" = "randomisation_outcome"))

dat <- dat_all |>
  filter(vax_first) |>
  # Some parents have duplicate "first" vaccines, presumably twins
  # just take one of them
  filter(row_number() == 1, .by = parent_id) |>
  arrange(date_vax_due) |>
  mutate(
    id = seq_len(n()),
    agegrp = as.numeric(factor(age)),
    clinic = as.numeric(factor(clinic_id)),
    epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% 28 + 1
  ) |>
  mutate(epoch = if_else(epoch > 41, 41, epoch))

dat_cc <- dat_all |>
  filter(vax_first, cc_vax == 1) |>
  filter(row_number() == 1, .by = parent_id) |>
  arrange(date_vax_due) |>
  mutate(
    id = seq_len(n()),
    agegrp = as.numeric(factor(age)),
    clinic = as.numeric(factor(clinic_id)),
    epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% 28 + 1
  ) |>
  mutate(epoch = if_else(epoch > 12, 12, epoch))


tte_seq <- seq(-28, 28, 1)
tte_seq_id <- expand_grid(id = dat$id, time = tte_seq)
tte_limit <- 28
tte_int <- c(-14, 0, 7)

dat_tte <- dat |>
  select(id, arm, control, framing, timing, agegrp, clinic, epoch, vax_rec_ot, tt_vax_cens) |>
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
    y = as.integer(ttec == time) * event
  ) |>
  group_by(arm, arm_active, age, control, framing, timing, clinic, epoch, time) |>
  summarise(n = n(), y = sum(y), .groups = "drop")

dat_tte_cc <- dat_cc |>
  select(id, arm, control, framing, timing, agegrp, clinic, epoch, vax_rec_ot, tt_vax_cens) |>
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
    y = as.integer(ttec == time) * event
  ) |>
  group_by(arm, age, control, framing, timing, clinic, epoch, time) |>
  summarise(n = n(), y = sum(y), .groups = "drop")

clinic_label <- dat |>
  select(clinic, clinic_id) |>
  distinct() |>
  arrange(clinic) |>
  rename(clinic_lab = clinic_id)
clinic_label_cc <- dat_cc |>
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
epoch_label_cc <- dat_cc |>
  select(epoch, date_vax_due) |>
  mutate(date_vaccine_due = as_date(date_vax_due)) |>
  summarise(min_date = min(date_vax_due), max_date = max(date_vax_due), .by = epoch) |>
  arrange(epoch) |>
  unite("epoch_lab", min_date, max_date, sep = " - ")


# Empirical time-to-event estimates ----

## Arm ----
timings <- data.frame(
  Timing = c(1, 2, 3),
  day = c(-14, 0, 7)
)
lifetable_arm <- dat_tte |>
  group_by(arm, framing, timing, time) |>
  summarise(n = sum(n), y = sum(y), .groups = "drop") |>
  group_by(Arm = arm, Framing = framing, Timing = timing) |>
  mutate(
    Hazard = y / n,
    Survival = cumprod(1 - Hazard),
    Probability = Hazard * lag(Survival, default = 1)
  ) |>
  pivot_longer(Hazard:Probability) |>
  ungroup()
lifetable_arm_all <- lifetable_arm |>
  mutate(
    grp = Arm,
    ctrl = factor(if_else(Arm == 0, 1, 0)),
    Arm = NULL, Framing = NULL, Timing = NULL
  )
lifetable_arm |>
  filter(name == "Survival", Arm > 0) |>
  ggplot(aes(time, 1 - value)) +
  facet_grid(Framing ~ Timing, scales = "free_y", labeller = label_both) +
  geom_line(
    data = lifetable_arm_all |>
      filter(name == "Survival", ctrl == 0),
    aes(group = grp), colour = "grey75"
  ) +
  geom_line(
    data = lifetable_arm_all |>
      filter(name == "Survival", ctrl == 1),
    aes(group = grp), colour = "red", linetype = 2
  ) +
  geom_line() +
  geom_vline(data = timings, aes(xintercept = day), linetype = 3) +
  labs(x = "Days (relative to due date)", y = "Cumulative proportion vaccinated") +
  scale_x_continuous(breaks = seq(-28, 28, 7)) +
  theme(
    strip.background = element_blank(),
    strip.placement = "outside"
  )

## Age ----
lifetable_arm_age <- dat_tte |>
  group_by(age, arm, framing, timing, time) |>
  summarise(n = sum(n), y = sum(y), .groups = "drop") |>
  group_by(Age = age, Arm = arm, Framing = framing, Timing = timing) |>
  mutate(
    Hazard = y / n,
    Survival = cumprod(1 - Hazard),
    Probability = Hazard * lag(Survival, default = 1)
  ) |>
  pivot_longer(Hazard:Probability) |>
  ungroup()
lifetable_arm_age_all <- lifetable_arm_age |>
  mutate(
    grp = Arm,
    ctrl = factor(if_else(Arm == 0, 1, 0)),
    Arm = NULL, Framing = NULL, Timing = NULL
  )
lifetable_arm_age |>
  filter(name == "Survival", Arm > 0) |>
  ggplot(aes(time, 1 - value)) +
  facet_grid(Framing + Timing ~ Age, scales = "free_y", labeller = label_both) +
  geom_line(
    data = lifetable_arm_age_all |>
      filter(name == "Survival", ctrl == 0),
    aes(group = grp), colour = "grey75"
  ) +
  geom_line(
    data = lifetable_arm_age_all |>
      filter(name == "Survival", ctrl == 1),
    aes(group = grp), colour = "red", linetype = 2
  ) +
  geom_line() +
  geom_vline(data = timings, aes(xintercept = day), linetype = 3) +
  labs(x = "Days (relative to due date)", y = "Cumulative proportion vaccinated") +
  scale_x_continuous(breaks = seq(-28, 28, 7)) +
  theme(
    strip.background = element_blank(),
    strip.placement = "outside"
  )


lifetable_arm_age <- dat_tte |>
  group_by(age, timing, time) |>
  summarise(n = sum(n), y = sum(y), .groups = "drop") |>
  group_by(Age = age, Timing = timing) |>
  mutate(
    Hazard = y / n,
    Survival = cumprod(1 - Hazard),
    Probability = Hazard * lag(Survival, default = 1)
  ) |>
  pivot_longer(Hazard:Probability) |>
  ungroup()
lifetable_arm_age_all <- lifetable_arm_age |>
  mutate(
    grp = Timing,
    ctrl = factor(if_else(Timing == 0, 1, 0)),
    Timing = NULL
  )
lifetable_arm_age |>
  filter(name == "Survival", Timing > 0) |>
  ggplot(aes(time, 1 - value)) +
  facet_grid(Timing ~ Age, scales = "free_y", labeller = label_both) +
  geom_line(
    data = lifetable_arm_age_all |>
      filter(name == "Survival", ctrl == 0),
    aes(group = grp), colour = "grey75"
  ) +
  geom_line(
    data = lifetable_arm_age_all |>
      filter(name == "Survival", ctrl == 1),
    colour = "red", linetype = 2
  ) +
  geom_line() +
  geom_vline(data = timings, aes(xintercept = day), linetype = 3) +
  labs(x = "Days (relative to due date)", y = "Cumulative proportion vaccinated") +
  scale_x_continuous(breaks = seq(-28, 28, 7)) +
  theme(
    strip.background = element_blank(),
    strip.placement = "outside"
  )


# Model sampling ----

make_model_3_data <- function(dat, tt_seq, k) {
  tt <- max(tte_seq) + 1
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
    sd_age = 5,
    sd_clinic = 1,
    sd_epoch = 1,
    sd_time = 10
  ))
}

make_model_3_data2 <- function(dat, tte_seq, k) {
  tt <- max(tte_seq) + 1
  timings <- get_intervention_map()$timing
  timings[1] <- 1

  # Smooth term, low-rank thin-plate spline
  sm <- smoothCon(s(t, k = k),
    data = data.frame(t = tte_seq),
    absorb.cons = TRUE,
    diagonal.penalty = TRUE,
    # scale.penalty = TRUE,
    modCon = 3
  )[[1]]
  ss <- smooth2random(sm, "", type = 2)
  s <- ss$rand$Xr
  x <- ss$Xf

  Wdes <- cbind(1, x)
  Zdes <- s
  Xdes <- get_design()$X

  return(list(
    N = nrow(dat),
    N_age = 6,
    ncX = ncol(Xdes),
    nrX = nrow(Xdes),
    ncW = ncol(Wdes),
    nrW = nrow(Wdes),
    ncZ = ncol(Zdes),
    nrZ = nrow(Zdes),
    N_clinics = max(dat$clinic),
    N_epochs = max(dat$epoch),
    y = dat$y,
    n = dat$n,
    X = Xdes,
    W = Wdes,
    Z = Zdes,
    arm = dat$arm + 1,
    arm_active = dat$arm_active,
    age = dat$age,
    time = dat$time + tt,
    clinic = dat$clinic,
    epoch = dat$epoch,
    s = s,
    sd_trt = rep(1, ncol(X)),
    sd_age = 5,
    sd_clinic = 1,
    sd_epoch = 1,
    sd_time = 10
  ))
}

dd <- make_model_3_data(dat_tte, tte_seq, 10)
dd_cc <- make_model_3_data(dat_tte_cc, tte_seq, 10)

# dd <- make_model_3_data2(dat_tte, tte_seq, 10)

if (refit_model) {
  stanmod <- cmdstan_model(file.path("stan", "secondary-tte-model-age.stan"))
  # stanmod <- cmdstan_model(file.path("stan", "secondary-tte-model-age2.stan"))

  fit <- stanmod$sample(
    data = dd,
    seed = 71245,
    chains = 8,
    parallel_chains = 8,
    iter_warmup = 100,
    iter_sampling = 100,
    adapt_delta = 0.80,
    refresh = 10
  )
  fit$save_object(file.path(out_mods, "secondary-tte-model-age-specific-first.rds"))

  fit_cc <- stanmod$sample(
    data = dd_cc,
    seed = 71245,
    chains = 8,
    parallel_chains = 8,
    iter_warmup = 500,
    iter_sampling = 250,
    adapt_delta = 0.99,
    refresh = 10
  )
  fit_cc$save_object(file.path(out_mods, "secondary-tte-model-age-specific-first-cc.rds"))
} else {
  fit <- readRDS(file.path(out_mods, "secondary-tte-model-age-specific-first.rds"))
  fit_cc <- readRDS(file.path(out_mods, "secondary-tte-model-age-specific-first-cc.rds"))
}

drws <- as_draws_rvars(fit$draws(c("beta_trt", "beta_age", "beta_time", "gamma_clinic", "gamma_epoch")))
drws$eta <- drop(get_design()$X[, -1] %**% drws$beta_trt)
sub_drws <- resample_draws(drws, ndraws = 10)

drws_cc <- as_draws_rvars(fit_cc$draws(c("beta_trt", "beta_age", "beta_time", "gamma_clinic", "gamma_epoch")))
drws_cc$eta <- drop(get_design()$X[, -1] %**% drws_cc$beta_trt)
sub_drws_cc <- resample_draws(drws_cc, ndraws = 100)


# Model Diagnostics ----

## Sampling was inefficient hitting max tree depth, but otherwise, no concerns
fit$diagnostic_summary()
fit$cmdstan_diagnose()

fit_cc$diagnostic_summary()
fit_cc$cmdstan_diagnose()

mcmc_trace(fit$draws("beta_trt"))
mcmc_trace(fit$draws("beta_age"))
mcmc_trace(fit$draws("beta_time"))
mcmc_trace(fit$draws(c("tau_clinic", "tau_epoch", "tau_time")))
mcmc_trace(fit$draws("gamma_epoch"))
mcmc_trace(fit$draws("gamma_clinic"))


# Model summaries -----

get_age_hazard_data <- function(drws, dd, arm = 1) {
  drws_surv <- lapply(1:6, function(i) {
    tibble(
      time = tte_seq,
      `logistic-hazard` = drop(
        dd$Xdes[[arm]] %**% drws$beta_trt +
          dd$Wdes[[i]] %**% drws$beta_age +
          dd$Zdes[[i]] %**% drws$beta_time
      ),
      # Hazard = rfun(plogis)(`logistic-hazard`),
      # Unvaccinated = rfun(cumprod)(1 - Hazard),
      # Vaccinated = 1 - Unvaccinated
    )
  }) |>
    bind_rows(.id = "age")
  # drws_surv <- drws_surv |>
  #   pivot_longer(`logistic-hazard`:Vaccinated, names_to = "measure", values_to = "posterior") |>
  #   mutate(
  #     measure = fct_inorder(measure),
  #     mean = mean(posterior),
  #     median = median(posterior),
  #     lo = quantile(posterior, probs = 0.025)[1, ],
  #     hi = quantile(posterior, probs = 0.975)[1, ]
  #   )
  return(drws_surv)
}

plot_age_hazard <- function(drws, dd, arm = 1) {
  drws_surv <- lapply(1:6, function(i) {
    tibble(
      time = tte_seq,
      `logistic-hazard` = drop(
        dd$Xdes[[arm]] %**% drws$beta_trt +
          dd$Wdes[[i]] %**% drws$beta_age +
          dd$Zdes[[i]] %**% drws$beta_time
      ),
      Hazard = rfun(plogis)(`logistic-hazard`),
      Unvaccinated = rfun(cumprod)(1 - Hazard),
      Vaccinated = 1 - Unvaccinated
    )
  }) |>
    bind_rows(.id = "age")
  drws_surv <- drws_surv |>
    pivot_longer(`logistic-hazard`:Vaccinated, names_to = "measure", values_to = "posterior") |>
    mutate(
      measure = fct_inorder(measure),
      mean = mean(posterior),
      median = median(posterior),
      lo = quantile(posterior, probs = 0.025)[1, ],
      hi = quantile(posterior, probs = 0.975)[1, ]
    )
  age_lab <- paste0(c(2, 4, 6, 12, 18, 48), "m")
  p_age <- ggplot(drws_surv, aes(time, group = age, fill = age, colour = age)) +
    facet_wrap(~measure, scales = "free_y") +
    geom_line(aes(y = median)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.25, colour = NA) +
    labs(
      x = "Days (relative to due date)",
      y = "Median (95% ETI)",
      colour = "Age group", fill = "Age group"
    ) +
    scale_x_continuous(breaks = seq(-28, 28, 14)) +
    scale_fill_viridis_d(labels = age_lab) +
    scale_color_viridis_d(labels = age_lab) +
    theme(
      strip.background = element_blank(),
      strip.placement = "outside"
    )
  return(p_age)
}

plot_arm_odds <- function(drws) {
  p_arm <- bind_cols(
    arm_labels,
    tibble(lor = drws$eta)
  ) |>
    ggplot(aes(xdist = exp(lor), y = frm_fac)) +
    facet_grid(tim_fac ~ ., scales = "free_y", space = "free_y", switch = "y") +
    stat_pointinterval(.width = c(0.8, 0.95), point_size = 1.5) +
    geom_vline(xintercept = 1, linetype = 2) +
    labs(x = "SMS effect (odds ratio, log-scale)", y = "Assigned SMS arm") +
    scale_y_discrete(limits = rev) +
    scale_x_continuous(trans = "log10", breaks = c(0.5, 0.66, 0.8, 0.91, 1, 1.1, 1.25, 1.5, 2)) +
    theme(strip.placement = "outside", panel.border = element_rect(fill = NA))
  return(p_arm)
}

plot_epoch_clinic_odds <- function(drws, epoch_labels, clinic_labels) {
  p_epoch <- bind_cols(
    epoch_labels,
    as_tibble(drws["gamma_epoch"])
  ) |>
    ggplot(aes(xdist = exp(gamma_epoch), y = epoch_lab)) +
    stat_pointinterval(.width = c(0.8, 0.95), point_size = 1.5) +
    geom_vline(xintercept = 1, linetype = 2) +
    labs(x = "Epoch effect (odds ratio, log-scale)", y = "Epoch date range") +
    scale_y_discrete(limits = rev) +
    scale_x_continuous(trans = "log10", breaks = c(0.5, 0.66, 0.8, 1, 1.25, 1.5, 2, 4))

  p_clinic <- bind_cols(
    clinic_labels,
    as_tibble(drws["gamma_clinic"])
  ) |>
    ggplot(aes(xdist = exp(gamma_clinic), y = clinic_lab)) +
    stat_pointinterval(.width = c(0.8, 0.95), point_size = 1.5) +
    geom_vline(xintercept = 1, linetype = 2) +
    labs(x = "Clinic effect (odds ratio, log-scale)", y = "Clinic code") +
    scale_y_discrete(limits = rev) +
    scale_x_continuous(trans = "log10", breaks = c(0.2, 0.5, 1, 2, 5))

  p_or_2 <- p_epoch | p_clinic
  return(p_or_2)
}

p_age <- plot_age_hazard(drws, dd)
p_arm <- plot_arm_odds(drws)
p_epoch_clinic <- plot_epoch_clinic_odds(drws, epoch_label, clinic_label)

ggsave(
  file.path(out_figs, "vax-tte-odds-age-first.pdf"),
  p_age,
  device = cairo_pdf,
  dpi = 144,
  height = 4,
  width = 6
)
ggsave(
  file.path(out_figs, "vax-tte-odds-arm-first.pdf"),
  p_arm,
  device = cairo_pdf,
  dpi = 144,
  height = 4,
  width = 4
)
ggsave(
  file.path(out_figs, "vax-tte-odds-epoch-clinic-first.pdf"),
  p_epoch_clinic,
  device = cairo_pdf,
  dpi = 144,
  height = 4,
  width = 6
)

p_age_cc <- plot_age_hazard(drws_cc, dd_cc)
p_arm_cc <- plot_arm_odds(drws_cc)
p_epoch_clinic_cc <- plot_epoch_clinic_odds(drws_cc, epoch_label_cc, clinic_label_cc)

ggsave(
  file.path(out_figs, "vax-tte-odds-age-first-cc.pdf"),
  p_age_cc,
  device = cairo_pdf,
  dpi = 144,
  height = 4,
  width = 6
)
ggsave(
  file.path(out_figs, "vax-tte-odds-arm-first-cc.pdf"),
  p_arm_cc,
  device = cairo_pdf,
  dpi = 144,
  height = 4,
  width = 4
)
ggsave(
  file.path(out_figs, "vax-tte-odds-epoch-clinic-first-cc.pdf"),
  p_epoch_clinic_cc,
  device = cairo_pdf,
  dpi = 144,
  height = 4,
  width = 6
)


# Age/arm specific logistic-hazard
age_haz_ref <- lapply(1:13, \(.x) get_age_hazard_data(sub_drws, dd, arm = .x))
age_haz_ref <- bind_rows(age_haz_ref, .id = "arm") |>
  mutate(arm = as.numeric(arm) - 1, age = as.numeric(age))
# Subject specific shifts
clinic_i <- sub_drws$gamma_clinic[dat$clinic]
epoch_i <- sub_drws$gamma_epoch[dat$epoch]
haz_to_vax <- function(x) {
  1 - cumprod(1 - plogis(x))
}
rfun_haz_to_vax <- rfun(haz_to_vax)
# Subjecti-specific Pr(vax by day d)
vax_i <- sapply(1:nrow(dat), \(i) {
  rfun_haz_to_vax(
    with(
      age_haz_ref,
      `logistic-hazard`[arm == dat$arm[i] & age == dat$agegrp[i]] + clinic_i[i] + epoch_i[i]
    )
  )
})




p <- ggplot(age_haz_ref, aes(time, ydist = `logistic-hazard`)) +
  ggh4x::facet_grid2(arm ~ age, scales = "free", independent = "y") +
  stat_pointinterval()

age_haz_ref |>
  left_join(arm_labels, by = "arm") |>
  left_join(age_label, by = c("age" = "agegrp")) |>
  filter(measure == "Vaccinated", time %in% c(-14, 0, 7, 28)) |>
  ggplot(aes(interaction(frm_fac, tim_fac), ydist = posterior)) +
  ggh4x::facet_grid2(time ~ age_lab, scales = "free", independent = "y") +
  stat_pointinterval() +
  scale_x_discrete("SMS message", guide = "axis_nested") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ylim(0, NA) +
  labs(y = "Probability of vaccination")


# Posterior predictive checks ----
XX <- get_design()$X
XXX <- XX[]

dat |>
  select(agegrp, arm, clinic, epoch) |>
  summarise(n = n(), .by = everything()) |>
  expand_grid(time = tte_seq) |>
  mutate(arm = arm + 1) |>
  left_join(arm_labels, by = "arm") |>
  mutate(
    arm_active = if_else(arm == 1, 0, as.numeric(time >= sms_time))
  )

eta1 <- dd$Wdes[[dat$agegrp[1]]] %**% sub_drws$beta_age +
  dd$Zdes[[dat$agegrp[1]]] %**% sub_drws$beta_time +
  sub_drws$gamma_epoch[dat$epoch[1]] +
  sub_drws$gamma_clinic[dat$clinic[1]]
haz <- rfun(plogis)(eta1)
surv <- rfun(cumprod)(1 - haz)
vax <- 1 - surv
pr <- c(haz[1], haz[-1] * surv[-length(surv)], surv[57])
tt <- rfun(sample.int)(58, 1, prob = pr) - 29

loghaz <- dd$X %**% sub_drws$beta_trt +
  dd$W %**% sub_drws$beta_age +
  dd$Z %**% sub_drws$beta_time +
  sub_drws$gamma_epoch[dd$epoch] +
  sub_drws$gamma_clinic[dd$clinic]
dat_grid <- dat_tte |>
  mutate(
    v = rfun(plogis)(loghaz)
  ) |>
  mutate(
    v = 1 - rfun(cumprod)(1 - v),
    .by = c(arm, age, control, framing, timing, clinic, epoch)
  ) |>
  filter(time == 28)

dat_grid <- dat_grid |>
  mutate(
    ypred = rfun(rbinom)(nrow(dat_grid), size = n, prob = v)
  )

p <- dat_grid |>
  summarise(
    n = sum(n),
    y = sum(y),
    v = n * rvar_sum(v) / sum(n),
    ypred = rvar_sum(ypred),
    .by = c(age, time)
  ) |>
  mutate(
    cp = cumsum(y) / max(n), .by = c(age),
    cpred =
    ) |>
  mutate(
    age = factor(age, labels = paste0(c("2", "4", "6", "12", "18", "48"), "m"))
  ) |>
  ggplot(aes(time, cp)) +
  facet_grid(. ~ age) +
  stat_interval(aes(ydist = v), size = 1) +
  geom_point(colour = "red", shape = 21, size = .5) +
  scale_x_continuous("Days from due date", breaks = seq(-28, 28, 7)) +
  scale_y_continuous("Proportion vaccinated", breaks = seq(0, 1, 0.2)) +
  theme(legend.position = "bottom")
ggsave(
  file.path(out_figs, "vax-tte-postpred-age-first.pdf"),
  p,
  device = cairo_pdf,
  dpi = 144,
  height = 2.5,
  width = 6.5
)

p <- dat_grid |>
  summarise(
    n = sum(n),
    y = sum(y),
    v = rvar_mean(Vaccinated),
    .by = c(age, timing, time)
  ) |>
  mutate(
    cp = cumsum(y) / max(n),
    .by = c(age, timing)
  ) |>
  mutate(
    age = factor(age, labels = paste0(c("2", "4", "6", "12", "18", "48"), "m")),
    timing = factor(timing, labels = c("None", "-14", "0", "7"))
  ) |>
  ggplot(aes(time, cp)) +
  facet_grid(timing ~ age) +
  stat_interval(aes(ydist = v), size = 1) +
  geom_point(colour = "red", shape = 21, size = .5) +
  scale_x_continuous("Days from due date", breaks = seq(-28, 28, 7)) +
  scale_y_continuous("Proportion vaccinated", breaks = seq(0, 1, 0.2)) +
  theme(legend.position = "bottom")
ggsave(
  file.path(out_figs, "vax-tte-postpred-age-timing-first.pdf"),
  p,
  device = cairo_pdf,
  dpi = 144,
  height = 4,
  width = 6.5
)



# Posterior predictive checks - cc ---

loghaz <- dd_cc$X %**% sub_drws_cc$beta_trt +
  dd_cc$W %**% sub_drws_cc$beta_age +
  dd_cc$Z %**% sub_drws_cc$beta_time +
  sub_drws_cc$gamma_epoch[dd_cc$epoch] +
  sub_drws_cc$gamma_clinic[dd_cc$clinic]
dat_grid <- dat_tte_cc |>
  mutate(
    v = drop(loghaz),
    v = rfun(plogis)(v)
  ) |>
  mutate(
    v = rfun(cumprod)(1 - v),
    v = 1 - v,
    .by = c(arm, age, control, framing, timing, clinic, epoch)
  )
p <- dat_grid |>
  summarise(
    n = sum(n),
    y = sum(y),
    v = rvar_mean(v),
    .by = c(age, time)
  ) |>
  mutate(
    cp = cumsum(y) / max(n), .by = c(age)
  ) |>
  mutate(
    age = factor(age, labels = paste0(c("2", "4", "6", "12", "18", "48"), "m"))
  ) |>
  ggplot(aes(time, cp)) +
  facet_grid(. ~ age) +
  stat_interval(aes(ydist = v), size = 1) +
  geom_point(colour = "red", shape = 21, size = .5) +
  scale_x_continuous("Days from due date", breaks = seq(-28, 28, 7)) +
  scale_y_continuous("Proportion vaccinated", breaks = seq(0, 1, 0.2)) +
  theme(legend.position = "bottom")
ggsave(
  file.path(out_figs, "vax-tte-postpred-age-first-cc.pdf"),
  p,
  device = cairo_pdf,
  dpi = 144,
  height = 2.5,
  width = 6.5
)

p <- dat_grid |>
  summarise(
    n = sum(n),
    y = sum(y),
    v = rvar_mean(Vaccinated),
    .by = c(age, timing, time)
  ) |>
  mutate(
    cp = cumsum(y) / max(n),
    .by = c(age, timing)
  ) |>
  mutate(
    age = factor(age, labels = paste0(c("2", "4", "6", "12", "18", "48"), "m")),
    timing = factor(timing, labels = c("None", "-14", "0", "7"))
  ) |>
  ggplot(aes(time, cp)) +
  facet_grid(timing ~ age) +
  stat_interval(aes(ydist = v), size = 1) +
  geom_point(colour = "red", shape = 21, size = .5) +
  scale_x_continuous("Days from due date", breaks = seq(-28, 28, 7)) +
  scale_y_continuous("Proportion vaccinated", breaks = seq(0, 1, 0.2)) +
  theme(legend.position = "bottom")
ggsave(
  file.path(out_figs, "vax-tte-postpred-age-timing-first-cc.pdf"),
  p,
  device = cairo_pdf,
  dpi = 144,
  height = 4,
  width = 6.5
)
