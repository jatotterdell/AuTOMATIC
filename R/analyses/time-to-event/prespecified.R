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
sdat <- make_standata_prespecified(dat_tte, 29, tte_seq)


# Model ----
smod <- cmdstan_model(file.path("stan", "middleware", "automatic_dtte_model.stan"))
sfit <- smod$sample(
  data = sdat,
  iter_warmup = 250,
  iter_sampling = 250,
  chains = 8,
  refresh = 5
)

drws <- as_draws_rvars(sfit$draws(
  c("beta_trt", "beta_age", "beta_time", "gamma_clinic", "gamma_epoch", "tau_clinic", "tau_epoch", "tau_time")
))
sub_drws <- resample_draws(drws, ndraws = 100)


# Model summaries ----
get_hazard_data <- function(drws, dd, arm = 1) {
  drws_surv <- tibble(
    time = tte_seq,
    `log-hazard` = drop(
      dd$Xdes[[arm]] %**% drws$beta_trt +
        # dd$Wdes %**% drws$beta_age +
        dd$Zdes %**% drws$beta_time
    ),
    Hazard = rfun(plogis)(`log-hazard`),
    Unvaccinated = rfun(cumprod)(1 - Hazard),
    Vaccinated = 1 - Unvaccinated
  )
  drws_surv <- drws_surv |>
    pivot_longer(`log-hazard`:Vaccinated, names_to = "measure", values_to = "posterior") |>
    mutate(
      measure = fct_inorder(measure),
      mean = mean(posterior),
      median = median(posterior),
      lo = quantile(posterior, probs = 0.025)[1, ],
      hi = quantile(posterior, probs = 0.975)[1, ]
    )
  return(drws_surv)
}

plot_hazard <- function(drws, dd, arm = 1) {
  D <- get_hazard_data(drws, dd, arm)
  p <- ggplot(D, aes(time)) +
    facet_wrap(~measure, scales = "free_y") +
    geom_line(aes(y = median)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.25, colour = NA) +
    labs(
      x = "Days (relative to due date)",
      y = "Median (95% ETI)",
      colour = "Age group", fill = "Age group"
    ) +
    scale_x_continuous(breaks = seq(-28, 28, 14)) +
    theme(
      strip.background = element_blank(),
      strip.placement = "outside"
    )
  return(p)
}

out <- get_hazard_data(drws, sdat, arm = 1)
plot_hazard(drws, sdat)


loghaz <- sdat$X %**% sub_drws$beta_trt +
  sdat$W %**% sub_drws$beta_age +
  sdat$Z %**% sub_drws$beta_time +
  sub_drws$gamma_epoch[sdat$epoch] +
  sub_drws$gamma_clinic[sdat$clinic]
dat_grid <- dat_tte |>
  mutate(
    loghaz = drop(loghaz),
    Hazard = rfun(plogis)(loghaz)
  ) |>
  mutate(
    Unvaccinated = rfun(cumprod)(1 - Hazard),
    Vaccinated = 1 - Unvaccinated,
    .by = c(arm, age, control, framing, timing, clinic, epoch)
  )
p <- dat_grid |>
  summarise(
    n = sum(n),
    y = sum(y),
    v = rvar_mean(Vaccinated),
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
