# This is the pre-specified model which assumes a shared baseline function
# Upon looking at the data, it's clear that the hazard depends heavily on the age of scheduled vaccination,
# or at least, there is a big difference between 2m and other ages.
# For reference, the pre-specified model is used here, but preference is for a model
# in which each age group has it's own baseline hazard function.

# Setup ----
library(tidyverse)
library(HRW)
library(qs)
library(cmdstanr)
library(posterior)
library(mgcv)
library(HDInterval)
library(matrixStats)
library(survival)

library(paletteer)
library(ggdist)
library(gt)
library(patchwork)

options(mc.cores = 12)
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
source(file.path("R", "analyses", "time-to-event", "shared.R"))


# Data ----
process_tte_data()

tte_dat <- dat |>
  select(id, arm, timing, framing, agegrp, clinic, epoch, tt_vax_cens, vax_rec_ot) |>
  mutate(
    tte = case_when(
      is.na(tt_vax_cens) ~ 28,
      tt_vax_cens >= 28 ~ 28,
      TRUE ~ tt_vax_cens
    ),
    event = vax_rec_ot
  )

brks <- c(-28, -14, -7, 0, 7, 14, 29) - 1
d_brks <- diff(brks)

datsplt <- survSplit(
  Surv(tte, event) ~ .,
  data = tte_dat,
  cut = brks,
  zero = -29,
  episode = "interval"
) |>
  as_tibble() |>
  mutate(
    exposure = tte - tstart,
    interval = factor(
      interval,
      labels = paste("[", brks[-length(brks)] + 1, ", ", brks[-1], "]", sep = "")
    )
  )
priors <- datsplt |>
  summarise(
    e = sum(exposure),
    n = n(),
    y = sum(event),
    .by = c(agegrp, interval)
  ) |>
  mutate(a0 = y / e, b0 = 1) |>
  arrange(agegrp, interval)
a0 <- priors |>
  select(agegrp, interval, a0) |>
  pivot_wider(names_from = agegrp, values_from = a0) |>
  select(-interval) |>
  as.matrix()
sms_interval <- findInterval(c(-28, -14, 0, 7), brks)

X <- get_design()$X[tte_dat$arm + 1, -1]
sdat <- list(
  N = nrow(tte_dat),
  K = ncol(X),
  J = length(brks) - 1,
  A = 6,
  y = tte_dat$tte,
  v = tte_dat$event,
  s = brks,
  X = X,
  M_site = max(tte_dat$clinic),
  M_epoch = max(tte_dat$epoch),
  site = tte_dat$clinic,
  epoch = tte_dat$epoch,
  age = tte_dat$agegrp,
  trt_int = sms_interval[tte_dat$timing + 1],
  a0 = a0,
  b0 = matrix(1, length(brks) - 1, 6),
  b_sd = rep(1, ncol(X))
)

# Model ----
smod <- cmdstan_model(file.path("stan", "pwe.stan"), force_recompile = TRUE)
sfit <- smod$sample(
  data = sdat,
  chains = 8,
  iter_warmup = 250,
  iter_sampling = 500,
  refresh = 10,
  adapt_delta = 0.98
)
sfit$save_object(file.path(out_mods, "pwe-model-first.rds"))
sdrw <- as_draws_rvars(sfit$draws())
sdrw$eta <- drop(get_design()$X[, -1] %**% sdrw$b)
sdrw_sub <- resample_draws(sdrw, ndraws = 500)

# The intervention is time-varying, so for each arm,
# Need to allow varying hazard

lambda <- sdrw_sub$lambda
arm_interval <- rep(sms_interval, c(1, 4, 4, 4))
# Flag for whether intervention applies in each interval
int_mat <- t(sapply(arm_interval, \(z) findInterval(1:6, z)))
haz_tv <- sdrw_sub$eta * int_mat
rfun(sweep)(int_mat, 2, lambda[, 1], "*")

lambda_i <- t(lambda)[tte_dat$agegrp, ]
eta_i <- exp(haz_tv[tte_dat$arm + 1, ] +
  sdrw_sub$gamma_site[tte_dat$clinic] +
  sdrw_sub$gamma_epoch[tte_dat$epoch])
haz_i <- lambda_i * eta_i
chaz_i <- rfun(rowCumsums)(sweep(haz, 2, diff(brks), "*"))
surv_i <- exp(-chaz_i)
colnames(surv_i) <- c(-14, -7, 0, 7, 14, 28)
pred_surv_i <- apply(surv_i, 2, \(x) rfun(rbinom)(nrow(surv_i), 1, x))
pred_surv_i <- do.call(cbind, pred_surv_i)

retrodict_check <- function(dat, grp) {
  retro_dat <- dat |>
    select(id, {{ grp }}) |>
    bind_cols(as_tibble(1 - pred_surv_i)) |>
    summarise(
      across(`-14`:`28`, ~ rvar_mean(.x)),
      .by = {{ grp }}
    ) |>
    pivot_longer(-1, names_to = "day") |>
    mutate(day = as.numeric(day)) |>
    mutate(diff = value / (1 - value[1]), .by = {{ grp }}) |>
    arrange({{ grp }})
  sample_dat <- datsplt |>
    select(id, {{ grp }}, interval, event) |>
    summarise(
      n = n(),
      y = sum(event),
      h = y / n,
      .by = c({{ grp }}, interval)
    ) |>
    mutate(
      day = c(-14, -7, 0, 7, 14, 28),
      cn = cumsum(y),
      S = 1 - cumprod(1 - h),
      pn = cn / n[1],
      .by = {{ grp }}
    ) |>
    arrange({{ grp }})
  return(left_join(sample_dat, retro_dat, by = join_by({{ grp }}, day)))
}

ret_age <- retrodict_check(tte_dat, agegrp)
p1 <- ret_age |>
  ggplot() +
  facet_wrap(~agegrp, ncol = 4) +
  stat_interval(aes(ydist = value, x = day), size = 2) +
  geom_point(aes(x = day, y = S), colour = "red", shape = 21, size = 2) +
  labs(colour = "Interval", y = "Proportion vaccinated") +
  ylim(0, NA) +
  scale_x_continuous("Day", breaks = seq(-28, 28, by = 7))

ret <- retrodict_check(tte_dat, epoch)
p1 <- ret |>
  ggplot() +
  facet_wrap(~epoch, ncol = 4) +
  stat_interval(aes(ydist = value, x = day), size = 2) +
  geom_point(aes(x = day, y = S), colour = "red", shape = 21, size = 2) +
  labs(colour = "Interval", y = "Cumulative\nincidence") +
  ylim(0, NA) +
  scale_x_continuous("Day", breaks = seq(-28, 28, by = 7))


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

plot_arm_odds(sdrw)
