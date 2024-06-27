# Analysis of all vaccine occasions, rather than just first
# A few things to note:
# - the same child may have multiple parents, so expect more parents than randomisations
#   all parents of the same child get the same SMS
# - the same parent may have multiple children
#   each parent gets the same SMS for all of their children
# So, to allow for multiple vaccination occasions per child, we introduce a random effect for parent only
# which is assumed to apply for all of their children.
# No allowance is made for co-parents (e.g. by assigning them the same random effect)
# but no reason this couldn't be done. Just involves more time and effort than I currently have.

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

options(mc.cores = 4)
readRenviron(".env")
refit_model <- FALSE

out_figs <- file.path("out", "primary", "figures")
out_tabs <- file.path("out", "primary", "tables")
out_mods <- file.path("out", "primary", "models")
mod_path <- file.path("stan", "automatic_lr_parent_model.stan")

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
  arrange(date_vax_due)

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
  arrange(date_vax_due) |>
  mutate(
    id = seq_len(n()),
    parent = as.numeric(fct_inorder(parent_id)),
    agegrp = as.numeric(factor(age)),
    clinic = as.numeric(factor(clinic_id)),
    epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% 28 + 1
  ) |>
  mutate(epoch = if_else(epoch > 41, 41, epoch))

dat_log <- dat |>
  select(parent, arm, control, framing, timing, agegrp, clinic, epoch, vax_rec_ot) |>
  rename(age = agegrp)
standat_log <- make_stan_data_logistic(dat_log)
standat_log$y <- dat_log$vax_rec_ot
standat_log$M_parent <- length(unique(dat_log$parent))
standat_log$parent <- dat_log$parent
standat_log <- standat_log[-13] # Remove n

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
  mutate(age_lab = fct_inorder(paste0(age_lab, "m")))

epoch_label <- dat |>
  select(epoch, date_vax_due) |>
  mutate(date_vaccine_due = as_date(date_vax_due)) |>
  summarise(min_date = min(date_vax_due), max_date = max(date_vax_due), .by = epoch) |>
  arrange(epoch) |>
  unite("epoch_lab", min_date, max_date, sep = " - ")


# Model ----
if (refit_model) {
  stanmod <- cmdstan_model(mod_path)
  fit <- stanmod$sample(
    data = standat_log,
    seed = 71245,
    chains = 8,
    parallel_chains = 8,
    iter_warmup = 500,
    iter_sampling = 500,
    adapt_delta = 0.97,
    refresh = 10
  )
  fit$save_object(file.path(out_mods, "primary-model-all.rds"))
}

# Draws ----
drws <- as_draws_rvars(fit$draws())
drws$eta <- standat_log$Xdes %**% drws$beta_trt
drws$lor <- drws$eta - drws$eta[1]
drws$lor_age <- standat_log$Wdes %**% drws$beta_age
drws$lor_age <- drws$lor_age - drws$lor_age[4]
drws$beta_trt_c <- get_design()$Q %**% drws$beta_trt
drws$beta_me <- get_design()$Xmain %**% drws$beta_trt_c
drws_sub <- resample_draws(drws, ndraws = 500)

p_arm <- bind_cols(
  arm_labels,
  as_tibble(drws["lor"])
) |>
  ggplot(aes(xdist = exp(lor), y = frm_fac)) +
  facet_grid(tim_fac ~ ., scales = "free_y", space = "free_y", switch = "y") +
  stat_pointinterval(.width = c(0.8, 0.95), point_size = 1.5) +
  geom_vline(xintercept = 1, linetype = 2) +
  labs(x = "SMS effect (odds ratio, log-scale)", y = "Assigned SMS arm") +
  scale_y_discrete(limits = rev) +
  scale_x_continuous(trans = "log10", breaks = c(0.5, 0.66, 0.8, 0.91, 1, 1.1, 1.25, 1.5, 2)) +
  theme(strip.placement = "outside", panel.border = element_rect(fill = NA))

p_age <- bind_cols(
  age_label,
  as_tibble(drws["lor_age"])
) |>
  ggplot(aes(xdist = exp(lor_age), y = age_lab)) +
  stat_pointinterval(.width = c(0.8, 0.95), point_size = 1.5) +
  geom_vline(xintercept = 1, linetype = 2) +
  labs(x = "Age effect (odds ratio, log-scale)", y = "Age of scheduled vaccination (months)") +
  scale_y_discrete(limits = rev) +
  scale_x_continuous(trans = "log10", breaks = c(0.5, 0.66, 0.8, 1, 1.25, 1.5, 2))

p_epoch <- bind_cols(
  epoch_label,
  as_tibble(drws["gamma_epoch"])
) |>
  ggplot(aes(xdist = exp(gamma_epoch), y = epoch_lab)) +
  stat_pointinterval(.width = c(0.8, 0.95), point_size = 1.5) +
  geom_vline(xintercept = 1, linetype = 2) +
  labs(x = "Epoch effect (odds ratio, log-scale)", y = "Epoch date range") +
  scale_y_discrete(limits = rev) +
  scale_x_continuous(trans = "log10", breaks = c(0.5, 0.66, 0.8, 1, 1.25, 1.5, 2, 4))

p_clinic <- bind_cols(
  clinic_label,
  as_tibble(drws["gamma_clinic"])
) |>
  ggplot(aes(xdist = exp(gamma_clinic), y = clinic_lab)) +
  stat_pointinterval(.width = c(0.8, 0.95), point_size = 1.5) +
  geom_vline(xintercept = 1, linetype = 2) +
  labs(x = "Clinic effect (odds ratio, log-scale)", y = "Clinic code") +
  scale_y_discrete(limits = rev) +
  scale_x_continuous(trans = "log10", breaks = c(0.2, 0.5, 1, 2, 5))

p_params <- as_tibble(drws$beta_trt_c, rownames = "term") |>
  mutate(
    term = fct_inorder(term),
    int = fct_inorder(c(
      "No SMS",
      "Average SMS",
      levels(arm_labels$tim_fac)[-1],
      levels(arm_labels$frm_fac)[-1],
      paste(arm_labels$tim_fac, arm_labels$frm_fac, sep = ", ")[-1]
    )),
    group = fct_inorder(c(rep("", 2), rep("Timing", 3), rep("Framing", 4), rep("Interaction", 12)))
  ) |>
  filter(term != "ctr") |>
  ggplot(aes(xdist = V1, y = int)) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y", switch = "y") +
  stat_pointinterval() +
  geom_vline(xintercept = 0, linetype = 3) +
  scale_y_discrete("Additive intervention effects and interactions", limits = rev) +
  scale_x_continuous(breaks = seq(-0.2, 0.5, by = 0.1)) +
  labs(x = "Median (95% CrI), conditional effect on log-odds") +
  theme(strip.placement = "outside", panel.border = element_rect(fill = NA))

p_or_1 <- p_arm | p_age
p_or_2 <- p_epoch | p_clinic

ggsave(
  file.path(out_figs, "vax-ontime-odds-arm-age-all.pdf"),
  p_or_1,
  device = cairo_pdf,
  dpi = 144,
  height = 4,
  width = 6
)
ggsave(
  file.path(out_figs, "vax-ontime-odds-epoch-clinic-all.pdf"),
  p_or_2,
  device = cairo_pdf,
  dpi = 144,
  height = 4,
  width = 6
)
ggsave(
  file.path(out_figs, "vax-ontime-logodds-additive-interaction-all.pdf"),
  p_params,
  device = cairo_pdf,
  dpi = 144,
  height = 4,
  width = 6
)


# Posterior predictive ----

posterior_predict <- function(drws, standat) {
  eta <- with(drws, {
    drop(
      standat$Xdes[standat$arm, ] %**% beta_trt +
        standat$Wdes[standat$age, ] %**% beta_age +
        gamma_clinic[standat$clinic] + gamma_epoch[standat$epoch] +
        gamma_parent[standat$parent]
    )
  })
  p <- rfun(plogis)(eta)
  yppc <- rfun(rbinom)(length(standat$y), 1, p)
  return(yppc)
}

ppc_summary <- function(dat, ...) {
  grp <- quos(...)
  ppc <- dat |>
    group_by(!!!grp) |>
    summarise(
      n = n(),
      y = sum(vax_rec_ot),
      p = y / n,
      y_ppc = rvar_sum(yppc),
      p_ppc = y_ppc / n
    )
  return(ppc)
}

yppc <- posterior_predict(drws_sub, standat_log)
ppc_dat <- bind_cols(dat_log, tibble(yppc = yppc)) |>
  mutate(
    control = factor(control, levels = c(0, 1), labels = c("Intervention", "Control")),
    age = factor(age, labels = age_label$age_lab),
    clinic = fct_rev(factor(clinic, labels = clinic_label$clinic_lab)),
    epoch = factor(epoch, label = epoch_label$epoch_lab)
  )
p1 <- ppc_plot(ppc_dat, arm) + labs(y = "Arm") + scale_y_continuous(breaks = 0:12)
p2 <- ppc_plot(ppc_dat, age) + labs(y = "Age")
p3 <- ppc_plot(ppc_dat, epoch) + labs(y = "Epoch")
p4 <- ppc_plot(ppc_dat, clinic) + labs(y = "Clinic")
g1 <- (p1 | p2) +
  plot_layout(guides = "collect")
g2 <- (p3 | p4) +
  plot_layout(guides = "collect")
g <- (g1 / g2) + plot_layout(heights = c(2, 5), guides = "collect")
ggsave(
  file.path(out_figs, "vax-ontime-postpred-all.pdf"),
  g,
  device = cairo_pdf,
  dpi = 144,
  height = 5,
  width = 6
)


# Counterfactual ----

cf_prediction <- function(drws, arm) {
  eta <- with(drws, {
    drop(
      standat_log$Xdes[rep(arm, standat_log$N), ] %**% beta_trt +
        standat_log$Wdes[standat_log$age, ] %**% beta_age +
        gamma_clinic[standat_log$clinic] + gamma_epoch[standat_log$epoch] + gamma_parent[standat_log$parent]
    )
  })
  p <- rfun(plogis)(eta)
  yppc <- rfun(rbinom)(nrow(dat_log), 1, p)
  return(p)
}

res <- sapply(1:13, \(x) cf_prediction(drws_sub, x))
names(res) <- paste0("arm_", arm_labels$arm)
res <- as_tibble(res)
dat_log_cf <- bind_cols(dat_log, res)

d_cf <- dat_log_cf |>
  summarise(across(starts_with("arm_"), ~ rvar_mean(.x)), .by = age) |>
  pivot_longer(starts_with("arm_"), names_to = "arm", values_to = "cf", names_prefix = "arm_") |>
  mutate(arm = as.numeric(arm)) |>
  left_join(arm_labels, by = "arm") |>
  left_join(age_label, by = c("age" = "agegrp"))
p_cf <- d_cf |>
  ggplot(aes(xdist = cf, y = frm_fac)) +
  ggh4x::facet_grid2(tim_fac ~ age_lab, scales = "free", space = "free_y", switch = "y") +
  stat_pointinterval(point_size = 1.5) +
  labs(
    x = "Standardised (to sample) proportion vaccinated on-time",
    y = "SMS message timing/framing"
  ) +
  scale_x_continuous(breaks = seq(0, 1, by = 0.05)) +
  scale_y_discrete(limits = rev) +
  theme(strip.placement = "outside", panel.border = element_rect(fill = NA))
ggsave(
  file.path(out_figs, "vax-ontime-cf-age-all.pdf"),
  p_cf,
  device = cairo_pdf,
  dpi = 144,
  height = 4,
  width = 6
)
