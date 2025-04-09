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
dat_all <- left_join(dat_all, arm_labels, by = c("rand" = "randomisation_outcome"))

dat <- dat_all |>
  # filter(vax_index) |>
  # Based on "randomisation unit" rather than "parent ID"
  # as parents of the same child get the same assignment,
  # and the "index" for the parental unit makes more sense than
  # letting each parent of the same child have an "index".
  filter(vax_index_rand) |>
  # One parent has duplicate "index" vaccines,
  # possibly siblings born on the same day but of different ages
  filter(row_number() == 1, .by = parent_id) |>
  arrange(date_vax_due) |>
  mutate(
    id = seq_len(n()),
    agegrp = as.numeric(factor(age)),
    clinic = as.numeric(factor(clinic_id)),
    epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% 28 + 1,
    rand = factor(rand_list_id)
  ) |>
  mutate(epoch = if_else(epoch > 41, 41, epoch))

dat_cc <- dat_all |>
  # filter(vax_index, cc_vax == 1) |>
  filter(vax_index_rand, rand_list_id < 4) |>
  filter(row_number() == 1, .by = parent_id) |>
  # Two "concurrent" index vaccines were much later than the others, due to SMS ineligibilities
  filter(date_vax_due < date("2022-04-01")) |>
  arrange(date_vax_due) |>
  mutate(
    id = seq_len(n()),
    agegrp = as.numeric(factor(age)),
    clinic = as.numeric(factor(clinic_id)),
    epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% 28 + 1,
    rand = factor(rand_list_id)
  ) |>
  mutate(
    epoch = case_when(
      epoch < 2 ~ 2,
      epoch > 14 ~ 14,
      TRUE ~ epoch
    ) - 1
  )

dat_log <- dat |>
  select(arm, control, framing, timing, frm_fac, tim_fac, agegrp, clinic, epoch, rand, vax_rec_ot) |>
  rename(y = vax_rec_ot, age = agegrp) |>
  mutate(
    n = 1,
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
dat_log_cc <- dat_cc |>
  select(arm, control, framing, timing, agegrp, clinic, epoch, rand, vax_rec_ot) |>
  rename(y = vax_rec_ot, age = agegrp) |>
  mutate(n = 1)


# Shared mesasge effect ----
fit1 <- glmer(
  y ~ msg_fac + age_fac + rand + (1 | clinic),
  data = dat_log,
  family = binomial()
)
exp(fixef(fit1)[2])
exp(confint(fit1, parm = 3, method = "Wald"))

# Shared timing effect ----
fit2 <- glmer(
  y ~ tim_fac + age_fac + rand + (1 | clinic),
  data = dat_log,
  family = binomial()
)
exp(fixef(fit2)[2:4])
exp(confint(fit2, parm = 3:5, method = "Wald"))

# Shared framing effect ----
fit3 <- glmer(
  y ~ frm_fac + age_fac + rand + (1 | clinic),
  data = dat_log,
  family = binomial()
)
exp(fixef(fit3)[2:5])
exp(confint(fit3, parm = 3:6, method = "Wald"))

# Combination effect (no interaction) ----
fit4 <- glmer(
  y ~ msg + msg:(frm_2 + frm_3 + frm_4 + tim_2 + tim_3) + age_fac + rand + (1 | clinic),
  data = dat_log,
  family = binomial()
)
exp(fixef(fit4)[c(2, 24:28)])
exp(confint(fit4, parm = c(2, 24:28) + 1, method = "Wald"))

# Saturated model ----
fit5 <- glmer(
  y ~ arm_fac + age_fac + rand + (1 | clinic),
  data = dat_log,
  family = binomial()
)
exp(fixef(fit5)[2:13])
exp(confint(fit5, parm = 2:14, method = "Wald"))


anova(fit1, fit2, fit3, fit4, fit5)
anova(fit1, fit5)
anova(fit1, fit4)
