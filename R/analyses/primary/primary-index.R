# Setup ----
library(tidyverse)
library(HRW)
library(qs)
library(cmdstanr)
library(posterior)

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
mod_path <- file.path("stan", "primary", "automatic_lr_model.stan")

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
  filter(vax_index) |>
  # Some parents have duplicate "index" vaccines, presumably twins which have come through
  # or some other issue with ID's. I just take one of them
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
  filter(vax_index, cc_vax == 1) |>
  filter(row_number() == 1, .by = parent_id) |>
  arrange(date_vax_due) |>
  mutate(
    id = seq_len(n()),
    agegrp = as.numeric(factor(age)),
    clinic = as.numeric(factor(clinic_id)),
    epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% 28 + 1
  ) |>
  mutate(epoch = if_else(epoch > 12, 12, epoch))

# dat_log <- dat |>
#   select(arm, control, framing, timing, agegrp, clinic, epoch, vax_rec_ot) |>
#   summarise(n = n(), y = sum(vax_rec_ot), .by = c(arm, control, framing, timing, agegrp, clinic, epoch)) |>
#   rename(age = agegrp)
dat_log <- dat |>
  select(arm, control, framing, timing, agegrp, clinic, epoch, vax_rec_ot) |>
  rename(y = vax_rec_ot, age = agegrp) |>
  mutate(n = 1)
standat_log <- make_stan_data_logistic(dat_log)
standat_log_sens2 <- make_stan_data_logistic_sens2(dat_log)
standat_log_sens3 <- make_stan_data_logistic_sens3(dat_log)
standat_log_sens4 <- make_stan_data_logistic_sens4(dat_log)
standat_log_sens5 <- make_stan_data_logistic_sens5(dat_log)

# dat_log_cc <- dat_cc |>
#   select(arm, control, framing, timing, agegrp, clinic, epoch, vax_rec_ot) |>
#   summarise(n = n(), y = sum(vax_rec_ot), .by = c(arm, control, framing, timing, agegrp, clinic, epoch)) |>
#   rename(age = agegrp)
dat_log_cc <- dat_cc |>
  select(arm, control, framing, timing, agegrp, clinic, epoch, vax_rec_ot) |>
  rename(y = vax_rec_ot, age = agegrp) |>
  mutate(n = 1)
standat_log_cc <- make_stan_data_logistic(dat_log_cc)
standat_log_cc_sens2 <- make_stan_data_logistic_sens2(dat_log_cc)
standat_log_cc_sens3 <- make_stan_data_logistic_sens3(dat_log_cc)
standat_log_cc_sens4 <- make_stan_data_logistic_sens4(dat_log_cc)
standat_log_cc_sens5 <- make_stan_data_logistic_sens5(dat_log_cc)

# Primary Model ----

## Frequentist checks
library(bayestestR)
library(mgcv)

Xdes <- model.matrix(
  ~ tim_fac * frm_fac,
  data = droplevels(arm_labels[-1, ]),
  contrasts.arg = list(tim_fac = contr.equalprior, frm_fac = contr.equalprior)
)
colnames(Xdes)[1] <- "sms"
colnames(Xdes)[2:3] <- c("t1", "t2")
colnames(Xdes)[4:6] <- c("f1", "f2", "f3")
colnames(Xdes)[7:12] <- c("t1f1", "t2f1", "t1f2", "t2f2", "t1f3", "t2f3")
Xdes2 <- rbind(0, Xdes)

arm_design <- bind_cols(arm_labels, as_tibble(Xdes2)) |>
  select(arm, sms, t1:t2f3)

dat_log_fac <- dat_log |>
  left_join(
    arm_design,
    by = "arm"
  ) |>
  mutate(
    arm = factor(arm),
    age = factor(age, levels = c(4, 1, 2, 3, 5, 6)),
    clinic = factor(clinic),
    tim_fac = factor(if_else(timing == 0, 1, timing)),
    frm_fac = factor(if_else(framing == 0, 1, framing))
  )
dat_log_fac_cc <- dat_log_cc |>
  left_join(
    arm_design,
    by = "arm"
  ) |>
  mutate(
    arm = factor(arm),
    age = factor(age, levels = c(4, 1, 2, 3, 5, 6)),
    clinic = factor(clinic),
    tim_fac = factor(if_else(timing == 0, 1, timing)),
    frm_fac = factor(if_else(framing == 0, 1, framing))
  )


fit0 <- gam(
  y ~ sms + age + clinic + s(epoch, k = 8),
  data = dat_log_fac,
  family = binomial()
)
fit1 <- gam(
  y ~ sms + t1 + t2 + f1 + f2 + f3 + age + clinic + s(epoch, k = 8),
  data = dat_log_fac,
  family = binomial()
)
fit2 <- gam(
  y ~ sms + t1 + t2 + f1 + f2 + f3 +
    t1f1 + t2f1 + t1f2 + t2f2 + t1f3 + t2f3 +
    age + clinic + s(epoch, k = 8),
  data = dat_log_fac,
  family = binomial()
)

exp(coef(fit0)[2])
exp(Xdes2[, 1:6] %*% coef(fit1)[2:7])
exp(Xdes2[, 1:12] %*% coef(fit2)[2:13])

fit0 <- gam(
  y ~ sms + age + clinic + s(epoch, k = 8),
  data = dat_log_fac_cc,
  family = binomial()
)
fit1 <- gam(
  y ~ sms + t1 + t2 + f1 + f2 + f3 + age + clinic + s(epoch, k = 8),
  data = dat_log_fac_cc,
  family = binomial()
)
fit2 <- gam(
  y ~ sms + t1 + t2 + f1 + f2 + f3 +
    t1f1 + t2f1 + t1f2 + t2f2 + t1f3 + t2f3 +
    age + clinic + s(epoch, k = 8),
  data = dat_log_fac_cc,
  family = binomial()
)

eff <- coef(fit0)[2]
se <- sqrt(vcov(fit0)[2, 2])
exp(c(eff - qnorm(1 - 0.05 / 2) * se, eff, eff + qnorm(1 - 0.05 / 2) * se))
exp(c(eff - qnorm(1 - 0.01 / 2) * se, eff, eff + qnorm(1 - 0.01 / 2) * se))
exp(c(eff - qnorm(1 - 0.005 / 2) * se, eff, eff + qnorm(1 - 0.005 / 2) * se))
pval <- 2 * (1 - pnorm(eff / se))

exp(Xdes2[, 1:6] %*% coef(fit1)[2:7])

eff <- drop(Xdes2[, 1:6] %*% coef(fit1)[2:7])
V <- vcov(fit1)[2:7, 2:7]
se <- sqrt(diag(Xdes2[, 1:6] %*% V %*% t(Xdes2[, 1:6])))

exp(rbind(
  eff - qnorm(1 - 0.05 / 2) * se,
  eff,
  eff + qnorm(1 - 0.05 / 2) * se
))

eff <- drop(Xdes2[, 1:12] %*% coef(fit2)[2:13])
V <- vcov(fit2)[2:13, 2:13]
se <- sqrt(diag(Xdes2[, 1:12] %*% V %*% t(Xdes2[, 1:12])))

exp(rbind(
  eff - qnorm(1 - 0.05 / 2) * se,
  eff,
  eff + qnorm(1 - 0.05 / 2) * se
))

# Frequentist consistent with Bayes results
ff <- gam(
  y ~ arm + age + clinic + s(epoch, k = 8),
  data = dat_log_fac,
  family = binomial(),
)
ff <- gamm(
  y ~ arm + age + s(epoch, k = 8),
  random = list(clinic = ~1),
  data = dat_log_fac,
  family = binomial(),
)


# Primary model ----
age_mod_pth <- file.path("stan", "primary", "automatic_lr_age_model.stan")
stanmod <- cmdstan_model(mod_path)
stanmod_age <- cmdstan_model(age_mod_pth)

fit <- stanmod$sample(
  data = standat_log,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 2500,
  adapt_delta = 0.98
)
fit$save_object(file.path(out_mods, "primary-model-index.rds"))
saveRDS(standat_log, file.path(out_mods, "primary-model-index-data.rds"))

fit_cc <- stanmod$sample(
  data = standat_log_cc,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 2500,
  adapt_delta = 0.98
)
fit_cc$save_object(file.path(out_mods, "primary-model-index-cc.rds"))
saveRDS(standat_log_cc, file.path(out_mods, "primary-model-index-cc-data.rds"))

# Intervention only model ----
fit <- stanmod$sample(
  data = standat_log_sens2,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 1250,
  adapt_delta = 0.97
)
fit$save_object(file.path(out_mods, "primary-model-index-sens2.rds"))
saveRDS(standat_log_sens2, file.path(out_mods, "primary-model-index-sens2-data.rds"))

fit_cc <- stanmod$sample(
  data = standat_log_cc_sens2,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 1250,
  adapt_delta = 0.98
)
fit_cc$save_object(file.path(out_mods, "primary-model-index-cc-sens2.rds"))
saveRDS(standat_log_cc_sens2, file.path(out_mods, "primary-model-index-cc-sens2-data.rds"))

# No interaction model ----
fit <- stanmod$sample(
  data = standat_log_sens3,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 1250,
  adapt_delta = 0.97,
  refresh = 25
)
fit$save_object(file.path(out_mods, "primary-model-index-sens3.rds"))
saveRDS(standat_log_sens3, file.path(out_mods, "primary-model-index-sens3-data.rds"))

fit_cc <- stanmod$sample(
  data = standat_log_cc_sens3,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 1250,
  adapt_delta = 0.97,
  refresh = 25
)
fit_cc$save_object(file.path(out_mods, "primary-model-index-cc-sens3.rds"))
saveRDS(standat_log_cc_sens3, file.path(out_mods, "primary-model-index-cc-sens3-data.rds"))

# Timing only model ----
fit <- stanmod$sample(
  data = standat_log_sens4,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 1250,
  adapt_delta = 0.97
)
fit$save_object(file.path(out_mods, "primary-model-index-sens4.rds"))
saveRDS(standat_log_sens4, file.path(out_mods, "primary-model-index-sens4-data.rds"))

fit_cc <- stanmod$sample(
  data = standat_log_cc_sens4,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 1250,
  adapt_delta = 0.98
)
fit_cc$save_object(file.path(out_mods, "primary-model-index-cc-sens4.rds"))
saveRDS(standat_log_cc_sens4, file.path(out_mods, "primary-model-index-cc-sens4-data.rds"))

# Framing only model ----
fit <- stanmod$sample(
  data = standat_log_sens5,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 1250,
  adapt_delta = 0.97
)
fit$save_object(file.path(out_mods, "primary-model-index-sens5.rds"))
saveRDS(standat_log_sens5, file.path(out_mods, "primary-model-index-sens5-data.rds"))

fit_cc <- stanmod$sample(
  data = standat_log_cc_sens5,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 1250,
  adapt_delta = 0.98
)
fit_cc$save_object(file.path(out_mods, "primary-model-index-cc-sens5.rds"))
saveRDS(standat_log_cc_sens5, file.path(out_mods, "primary-model-index-cc-sens5-data.rds"))


# Diffuse
standat_log_cc$sd_trt <- c(4, 4, rep(2, 11))
fit_cc <- stanmod$sample(
  data = standat_log_cc,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 1250,
  adapt_delta = 0.98
)
fit_cc$save_object(file.path(out_mods, "primary-model-index-cc-diffuse.rds"))
saveRDS(standat_log_cc, file.path(out_mods, "primary-model-index-cc-diffuse-data.rds"))


# Age-varying treatment effect ----
fit <- stanmod_age$sample(
  data = standat_log,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 2500,
  adapt_delta = 0.97
)
fit$save_object(file.path(out_mods, "primary-model-index-age.rds"))
saveRDS(standat_log, file.path(out_mods, "primary-model-index-age-data.rds"))


# Age-varying no-interaction ----
fit <- stanmod_age$sample(
  data = standat_log_sens3,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 1250,
  adapt_delta = 0.97
)
fit$save_object(file.path(out_mods, "primary-model-index-age-sens3.rds"))
saveRDS(standat_log_sens3, file.path(out_mods, "primary-model-index-age-sens3-data.rds"))


# Age-varying shared treatment effect ----
fit <- stanmod_age$sample(
  data = standat_log_sens2,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 1250,
  adapt_delta = 0.97
)
fit$save_object(file.path(out_mods, "primary-model-index-age-sens2.rds"))
saveRDS(standat_log_sens2, file.path(out_mods, "primary-model-index-age-sens2-data.rds"))


# Age-varying timing-shared treatment effect ----
fit <- stanmod_age$sample(
  data = standat_log_sens4,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 1250,
  adapt_delta = 0.97
)
fit$save_object(file.path(out_mods, "primary-model-index-age-sens4.rds"))
saveRDS(standat_log_sens4, file.path(out_mods, "primary-model-index-age-sens4-data.rds"))


# Age-varying framing-shared treatment effect ----
fit <- stanmod_age$sample(
  data = standat_log_sens5,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 1250,
  adapt_delta = 0.97
)
fit$save_object(file.path(out_mods, "primary-model-index-age-sens5.rds"))
saveRDS(standat_log_sens5, file.path(out_mods, "primary-model-index-age-sens5-data.rds"))
