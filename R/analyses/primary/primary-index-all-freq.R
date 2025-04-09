# Setup ----
library(tidyverse)
library(HRW)
library(qs)
library(lme4)

library(paletteer)
library(ggdist)
library(gt)
library(patchwork)

options(mc.cores = 8)
readRenviron(".env")
refit_model <- TRUE

out_figs <- file.path("out", "primary", "figures")
out_tabs <- file.path("out", "primary", "tables")
out_mods <- file.path("out", "primary", "models")
mod_path <- file.path("stan", "primary", "automatic_lr_parent_model.stan")
mod_path_no_parent <- file.path("stan", "primary", "automatic_lr_model.stan")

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
dat_all <- qread(file.path(Sys.getenv("AUTOMATIC_RDS"), "data-analysis.qs")) |>
  filter(sms_eligible)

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
    frm_fac = factor(framing, labels = c("None", "Neutral", "Positive", "Negative", "Social benefit"))
  )

dat_all <- left_join(dat_all, arm_labels, by = c("rand" = "randomisation_outcome"))

dat <- dat_all |>
  arrange(date_vax_due) |>
  mutate(
    id = seq_len(n()),
    parent = as.numeric(factor(rand_id)),
    agegrp = as.numeric(factor(age)),
    clinic = as.numeric(factor(clinic_id)),
    epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% 28 + 1,
    rand = factor(rand_list_id)
  ) |>
  mutate(epoch = if_else(epoch > 41, 41, epoch))

dat_log <- dat |>
  select(parent, arm, control, framing, timing, frm_fac, tim_fac, agegrp, clinic, epoch, rand, vax_rec_ot) |>
  rename(age = agegrp) |>
  mutate(
    n = 1,
    y = vax_rec_ot,
    arm_fac = factor(arm),
    msg = 1 - control,
    msg_fac = factor(msg),
    age_fac = factor(age, labels = c(2, 4, 6, 12, 18, 48)),
    frm_1 = as.numeric(framing == 1),
    frm_2 = as.numeric(framing == 2),
    frm_3 = as.numeric(framing == 3),
    frm_4 = as.numeric(framing == 4),
    tim_1 = as.numeric(timing == 1),
    tim_2 = as.numeric(timing == 2),
    tim_3 = as.numeric(timing == 3)
  )


# Shared mesasge effect ----
fit1 <- glmer(
  y ~ msg_fac + age_fac + rand + (1 | clinic) + (1 | parent),
  data = dat_log,
  family = binomial()
)
exp(fixef(fit1)[2])
exp(confint(fit1, parm = 4, method = "Wald"))

# Shared timing effect ----
fit2 <- glmer(
  y ~ tim_fac + age_fac + rand + (1 | clinic) + (1 | parent),
  data = dat_log,
  family = binomial()
)
exp(fixef(fit2)[2:4])
exp(confint(fit2, parm = 4:6, method = "Wald"))

# Age-varying effect ----
fit2 <- glmer(
  y ~ msg_fac * age_fac + rand + (1 | clinic) + (1 | parent),
  data = dat_log,
  family = binomial()
)
exp(fixef(fit2)[c(2, 24:28)])
exp(confint(fit2, parm = c(2, 24:28) + 2, method = "Wald"))

anova(fit1, fit2)
