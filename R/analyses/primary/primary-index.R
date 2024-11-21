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
    epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% 28 + 1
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
    epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% 28 + 1
  ) |>
  mutate(
    epoch = case_when(
      epoch < 2 ~ 2,
      epoch > 14 ~ 14,
      TRUE ~ epoch
    ) - 1
  )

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

# Models ----
mod_path <- file.path("stan", "primary", "primary-model.stan")
stanmod <- cmdstan_model(mod_path)
age_mod_pth <- file.path("stan", "primary", "primary-model-age-varying.stan")
stanmod_age <- cmdstan_model(age_mod_pth)
rnd_mod_pth <- file.path("stan", "primary", "primary-model-rand.stan")
stanmod_rnd <- cmdstan_model(rnd_mod_pth)


# MAIN ANALYSES ----

# Full model ----
fit <- stanmod$sample(
  data = standat_log,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 1250,
  adapt_delta = 0.98
)
fit$save_object(file.path(out_mods, "primary-model-index.rds"))
saveRDS(standat_log, file.path(out_mods, "primary-model-index-data.rds"))

# Shared message effect model ----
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

# Shared message timing effect model ----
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

# Shared message framing effect model ----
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

# Primary but by randomisation cohort instead of epoch - contemporaneous with control ----
# Here, rather than "date of vaccination" calendar time, we just used the randomisation cohort, rand_list_id
standat_log_rnd <- standat_log
standat_log_rnd$epoch <- dat$rand_list_id
standat_log_rnd$M_epoch <- max(dat$rand_list_id)
fit <- stanmod_rnd$sample(
  data = standat_log_rnd,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 1250,
  adapt_delta = 0.98
)
fit$save_object(file.path(out_mods, "primary-model-index-rand.rds"))
saveRDS(standat_log_rnd, file.path(out_mods, "primary-model-index-rand-data.rds"))


# CONTEMPORANEOUS WITH CONTROL ----

# Full model - contemporaneous with control ----
fit_cc <- stanmod$sample(
  data = standat_log_cc,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 1250,
  adapt_delta = 0.98
)
fit_cc$save_object(file.path(out_mods, "primary-model-index-cc.rds"))
saveRDS(standat_log_cc, file.path(out_mods, "primary-model-index-cc-data.rds"))


# Shared message effect model - contemporaneous with control ----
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


# No interaction model - contemporaneous with control ----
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


# Shared message timing effect model - contemporaneous with control ----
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


# Shared message framing effect model - contemporaneous with control ----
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


# Diffuse prior model ----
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


# Primary but by randomisation cohort instead of epoch - contemporaneous with control ----
# Here, rather than "date of vaccination" calendar time, we just used the randomisation cohort, rand_list_id
standat_log_cc_rnd <- standat_log_cc
standat_log_cc_rnd$epoch <- dat_cc$rand_list_id
standat_log_cc_rnd$M_epoch <- max(dat_cc$rand_list_id)
fit_cc <- stanmod_rnd$sample(
  data = standat_log_cc_rnd,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 1250,
  adapt_delta = 0.98
)
fit_cc$save_object(file.path(out_mods, "primary-model-index-cc-rand.rds"))
saveRDS(standat_log_cc_rnd, file.path(out_mods, "primary-model-index-cc-rand-data.rds"))


# AGE VARYING EFFECTS ----

# Age-varying treatment effect ----
fit <- stanmod_age$sample(
  data = standat_log,
  seed = 71245,
  chains = 8,
  parallel_chains = 8,
  iter_warmup = 500,
  iter_sampling = 1250,
  adapt_delta = 0.97
)
fit$save_object(file.path(out_mods, "primary-model-index-age.rds"))
saveRDS(standat_log, file.path(out_mods, "primary-model-index-age-data.rds"))

# Age-varying shared message effect ----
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

# Age-varying shared timing effect ----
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

# Age-varying shared framing effect ----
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
