# Setup ----
library(tidyverse)
library(HRW)
library(qs)
library(cmdstanr)
library(posterior)

library(paletteer)
library(ggdist)
library(gt)

options(mc.cores = 4)
readRenviron(".env")
refit_model <- FALSE

out_figs <- file.path("out", "primary", "figures")
out_tabs <- file.path("out", "primary", "tables")
out_mods <- file.path("out", "primary", "models")
mod_path <- file.path("stan", "automatic_lr_model.stan")

if (!dir.exists(out_figs)) dir.create(out_figs)
if (!dir.exists(out_tabs)) dir.create(out_tabs)
if (!dir.exists(out_mods)) dir.create(out_mods)

theme_set(
  theme_bw(
    base_size = 9,
    base_family = "Libertinus Serif"
  ) +
    theme(panel.grid.minor = element_blank())
)


# Functions ----
source(file.path("R", "middleware", "functions.R"))
source(file.path("R", "middleware", "trial_params.R"))
source(file.path("R", "analyses", "primary", "shared.R"))

# Data ----
dat_all <- qread(file.path(Sys.getenv("AUTOMATIC_RDS"), "data-analysis.qs"))
dat_all <- left_join(dat_all, get_intervention_map(), by = c("rand" = "randomisation_outcome"))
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
dat_log <- dat |>
  select(arm, control, framing, timing, agegrp, clinic, epoch, vax_rec_ot) |>
  summarise(n = n(), y = sum(vax_rec_ot), .by = c(arm, control, framing, timing, agegrp, clinic, epoch)) |>
  rename(age = agegrp)
standat_log <- make_stan_data_logistic(dat_log)

clinic_label <- dat |>
  select(clinic, clinic_id) |>
  distinct() |>
  arrange(clinic) |>
  rename(clinic_lab = clinic_id)
age_label <- dat |>
  select(agegrp, age) |>
  distinct() |>
  arrange(age) |>
  rename(age_lab = age) |>
  mutate(age_lab = paste0(age_lab, "m"))
epoch_label <- dat |>
  select(epoch, date_vax_due) |>
  mutate(date_vaccine_due = as_date(date_vax_due)) |>
  summarise(min_date = min(date_vax_due), max_date = max(date_vax_due), .by = epoch) |>
  arrange(epoch) |>
  unite("epoch_lab", min_date, max_date, sep = " - ")

arm_labels <- get_intervention_map() |>
  mutate(
    arm_fac = factor(arm),
    sms_fac = factor(control, levels = c(1, 0), labels = c("No SMS", "SMS")),
    tim_fac = factor(timing, labels = c("None", "-14 days", "0 days", "7 days")),
    frm_fac = factor(framing, labels = c("None", "Positive", "Negative", "Neutral", "Social norms"))
  )


# Descriptive ----

## Enrolment ----
p_enrol <- plot_enrolments_total(dat)
ggsave(
  file.path(out_figs, "enrolment-total-first.pdf"),
  p_enrol,
  device = cairo_pdf,
  dpi = 144,
  height = 3,
  width = 6
)

p_enrol_age <- plot_enrolments_by(dat, age)
ggsave(
  file.path(out_figs, "enrolment-age-first.pdf"),
  p_enrol_age,
  device = cairo_pdf,
  dpi = 144,
  height = 3,
  width = 6
)

p_enrol_clinic <- plot_enrolments_by(dat, clinic_id, ncol = 4) +
  scale_x_date(breaks = "4 months")
ggsave(
  file.path(out_figs, "enrolment-clinic-first.pdf"),
  p_enrol_clinic,
  device = cairo_pdf,
  dpi = 144,
  height = 5,
  width = 6
)


## Allocations
p_allocations <- plot_allocations(dat)
ggsave(
  file.path(out_figs, "allocations-first.pdf"),
  p_allocations,
  device = cairo_pdf,
  dpi = 144,
  height = 3,
  width = 6
)



## Vaccinations on-time ----
dat |>
  filter(cc_vax == 1) |>
  summarise(n = n(), y = sum(vax_rec_ot), p = y / n, .by = c(age, timing)) |>
  arrange(age, timing) |>
  pivot_wider(names_from = age, values_from = c(n, y, p), names_vary = "slowest")
dat |>
  filter(cc_vax == 1) |>
  summarise(n = n(), y = sum(vax_rec_ot), p = y / n, .by = c(age, ctrl)) |>
  arrange(age, ctrl)

tab_1 <- table_vaccination_on_time_1(dat)
tab_1_cc <- table_vaccination_on_time_1(filter(dat, cc_vax == 1))

## Vaccination timings ----
p_vax_timing_cc <- plot_vaccination_timing(filter(dat, cc_vax == 1), -28, 28)
p_vax_timing_cc_eligible <- plot_vaccination_timing(filter(dat, sms_eligible, cc_vax == 1), -28, 28)
p_vax_timing <- plot_vaccination_timing(dat, -28, 28) +
  coord_cartesian(xlim = c(-28, 28), ylim = c(0, 0.8), expand = FALSE)


# Model ----
if (refit_model) {
  stanmod <- cmdstan_model(mod_path)
  fit <- stanmod$sample(
    data = standat_log,
    seed = 71245,
    chains = 8,
    parallel_chains = 8,
    iter_warmup = 500,
    iter_sampling = 2500,
    adapt_delta = 0.97
  )
  fit$save_object(file.path(out_mods, "primary-model-first.rds"))
} else {
  fit <- readRDS(file.path(out_mods, "primary-model-first.rds"))
}
drws <- as_draws_rvars(fit$draws())
drws$eta <- standat_log$Xdes %**% drws$beta_trt
drws$lor <- drws$eta[-1] - drws$eta[1]
drws$beta_trt_c <- get_design()$Q %**% drws$beta_trt
drws$beta_me <- get_design()$Xmain %**% drws$beta_trt_c
drws_sub <- resample_draws(drws, ndraws = 500)


as_tibble(drws["lor"]) |>
  transmute(
    OR = exp(lor),
    mean = mean(OR),
    median = median(OR),
    lo = quantile(OR, probs = 0.025)[1, ],
    hi = quantile(OR, probs = 0.975)[1, ],
    pr = Pr(OR > 1)
  )


# Posterior ----
as_tibble(drws[["lor"]], rownames = "Intervention") |>
  mutate(
    OR = exp(value),
    Intervention = as.numeric(Intervention)
  ) |>
  left_join(arm_labels, by = c("Intervention" = "arm")) |>
  ggplot(aes(xdist = OR, y = arm_fac)) +
  facet_grid(tim_fac ~ ., space = "free", scales = "free_y") +
  stat_slabinterval(aes(fill = frm_fac), .width = c(0.80, 0.95), alpha = 0.5) +
  geom_vline(xintercept = 1, linetype = 2) +
  scale_x_continuous("Posterior odds ratio", trans = "log10", breaks = c(0.66, 0.8, 1, 1.25, 1.5, 2)) +
  scale_y_discrete("Intervention arm", limits = rev) +
  scale_fill_paletteer_d("colorblindr::OkabeIto") +
  labs(fill = "Framing") +
  theme(strip.placement = "outside")


as_tibble(drws$eta - drws$eta[3], rownames = "Intervention") |>
  mutate(
    Intervention = fct_inorder(Intervention)
  ) |>
  ggplot(aes(xdist = V1, y = Intervention)) +
  stat_slabinterval() +
  geom_vline(xintercept = 0, linetype = 2) +
  scale_y_discrete(limits = rev) +
  theme(strip.placement = "outside")


as_tibble(drws$beta_trt_c, rownames = "lab") |>
  filter(lab != "ctr") |>
  mutate(
    lab = fct_inorder(lab),
    group = factor(
      c(
        rep("Overall", 1),
        rep("Timing", 3),
        rep("Framing", 4),
        rep("Combination", 12)
      ),
      levels = c("Overall", "Timing", "Framing", "Combination")
    )
  ) |>
  ggplot(aes(xdist = V1, y = lab)) +
  facet_grid(group ~ ., scales = "free_y", switch = "both", space = "free_y") +
  stat_pointinterval() +
  geom_vline(xintercept = 0, linetype = 2) +
  scale_y_discrete(limits = rev) +
  theme(strip.placement = "outside")

as_tibble(drws$beta_me, rownames = "lab") |>
  filter(lab != "ctr") |>
  mutate(
    lab = fct_inorder(c(
      "Avg. intervention",
      paste("Timing", 1:3),
      paste("Framing", 1:4),
      paste("Timing", 1:3),
      paste("Framing", 1:4)
    )),
    group = factor(
      c(
        rep("Relative to control", 1),
        rep("Main effect", 7),
        rep("Relative to control", 7)
      )
    )
  ) |>
  ggplot(aes(xdist = V1, y = lab)) +
  facet_grid(group ~ ., scales = "free_y", switch = "both", space = "free_y") +
  stat_pointinterval() +
  geom_vline(xintercept = 0, linetype = 2) +
  scale_y_discrete(limits = rev) +
  theme(strip.placement = "outside")


# Counterfactual ----

y1 <- cf_prediction(drws_sub, 1)
y2 <- cf_prediction(drws_sub, 2)
y3 <- cf_prediction(drws_sub, 3)
y4 <- cf_prediction(drws_sub, 4)

dat_log |>
  mutate(
    y_cf_1 = y1,
    y_cf_2 = y2,
    y_cf_3 = y3,
    y_cf_4 = y4,
  ) |>
  summarise(
    n = sum(n),
    across(starts_with("y_cf"), ~ rvar_sum(.x) / n),
    .by = age
  ) |>
  arrange(age)


# Posterior predictive ----
yppc <- posterior_predict(drws, ndrws = 500)
ppc_dat <- bind_cols(dat_log, tibble(yppc = yppc)) |>
  mutate(
    control = factor(control, levels = c(0, 1), labels = c("Intervention", "Control")),
    age = factor(age, labels = age_label$age_lab),
    clinic = factor(clinic, labels = clinic_label$clinic_lab),
    epoch = factor(epoch, label = epoch_label$epoch_lab)
  )
ppc_plot(ppc_dat, arm)
ppc_plot(ppc_dat, timing)
ppc_plot(ppc_dat, framing)
ppc_plot(ppc_dat, age)
ppc_plot(ppc_dat, epoch)
ppc_plot(ppc_dat, clinic)

ppc <- ppc_summary(ppc_dat, age, epoch)
ppc |>
  ggplot(aes(xdist = p_ppc, y = epoch)) +
  facet_wrap(~age) +
  stat_interval() +
  geom_point(aes(x = p), colour = "red", shape = 21, size = 3)

ppc <- ppc_summary(ppc_dat, timing, epoch)
ppc |>
  ggplot(aes(xdist = p_ppc, y = epoch)) +
  facet_wrap(~timing) +
  stat_interval() +
  geom_point(aes(x = p), colour = "red", shape = 21, size = 3)
