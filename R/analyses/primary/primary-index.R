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
mod_path <- file.path("stan", "middleware", "automatic_lr_model.stan")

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
    arm_fac = factor(arm),
    sms_fac = factor(control, levels = c(1, 0), labels = c("No SMS", "SMS")),
    tim_fac = factor(timing, labels = c("None", "-14 days", "0 days", "7 days")),
    # frm_fac = factor(framing, labels = c("None", "Positive", "Negative", "Neutral", "Social norms"))
    frm_fac = factor(framing, labels = c("None", "Neutral", "Positive", "Negative", "Social benefit"))
  )

dat_all <- left_join(dat_all, arm_labels, by = c("rand" = "randomisation_outcome"))
dat <- dat_all |>
  filter(vax_index) |>
  # Some parents have duplicate "index" vaccines, presumably twins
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

dat_log <- dat |>
  select(arm, control, framing, timing, agegrp, clinic, epoch, vax_rec_ot) |>
  summarise(n = n(), y = sum(vax_rec_ot), .by = c(arm, control, framing, timing, agegrp, clinic, epoch)) |>
  rename(age = agegrp)
standat_log <- make_stan_data_logistic(dat_log)

dat_log_cc <- dat_cc |>
  select(arm, control, framing, timing, agegrp, clinic, epoch, vax_rec_ot) |>
  summarise(n = n(), y = sum(vax_rec_ot), .by = c(arm, control, framing, timing, agegrp, clinic, epoch)) |>
  rename(age = agegrp)
standat_log_cc <- make_stan_data_logistic(dat_log_cc)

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

# Descriptive ----

## Enrolment ----
p_enrol <- plot_enrolments_total(dat)
ggsave(
  file.path(out_figs, "enrolment-total-index.pdf"),
  p_enrol,
  device = cairo_pdf,
  dpi = 144,
  height = 2,
  width = 6
)

p_enrol_age <- plot_enrolments_by(dat, age)
ggsave(
  file.path(out_figs, "enrolment-age-index.pdf"),
  p_enrol_age,
  device = cairo_pdf,
  dpi = 144,
  height = 3,
  width = 6
)

p_enrol_clinic <- plot_enrolments_by(dat, clinic_id, ncol = 4) +
  scale_x_date(breaks = "4 months")
ggsave(
  file.path(out_figs, "enrolment-clinic-index.pdf"),
  p_enrol_clinic,
  device = cairo_pdf,
  dpi = 144,
  height = 4,
  width = 6
)


## Allocations ----
p_allocations <- plot_allocations(dat)
ggsave(
  file.path(out_figs, "allocations-index.pdf"),
  p_allocations,
  device = cairo_pdf,
  dpi = 144,
  height = 3,
  width = 6
)


## SMS messages ----
p_sms_receipt <- plot_sms_receipts(dat)
ggsave(
  file.path(out_figs, "sms-receipts-index.pdf"),
  p_sms_receipt,
  device = cairo_pdf,
  dpi = 144,
  height = 3,
  width = 6
)


## Vaccination timings ----
p_vax_timing <- plot_vaccination_timing(dat, -28, 28)
ggsave(
  file.path(out_figs, "time-to-vax-index.pdf"),
  p_vax_timing,
  device = cairo_pdf,
  dpi = 144,
  height = 2,
  width = 6
)

p_vax_timing_cc <- plot_vaccination_timing(filter(dat, cc_vax == 1), -28, 28)
ggsave(
  file.path(out_figs, "time-to-vax-index-contemporaneous.pdf"),
  p_vax_timing_cc,
  device = cairo_pdf,
  dpi = 144,
  height = 2,
  width = 6
)


## Vaccinations on-time ----
p_vax_ontime <- plot_vaccination_on_time(dat)

p_vax_trends_age <- plot_vaccination_ontime_age_trends(dat)
ggsave(
  file.path(out_figs, "vax-ontime-trends-age-index.pdf"),
  p_vax_trends_age,
  device = cairo_pdf,
  dpi = 144,
  height = 3,
  width = 6
)

p_vax_trends_clinic <- plot_vaccination_ontime_clinic_trends(dat)
ggsave(
  file.path(out_figs, "vax-ontime-trends-clinic-index.pdf"),
  p_vax_trends_clinic,
  device = cairo_pdf,
  dpi = 144,
  height = 5,
  width = 6
)

tab1 <- table_by_age_arm_timing(dat) |>
  as_latex() |>
  gsub(r"(\\toprule)", paste(
    r"(\\caption{On-time index vaccinations and vaccination timing by age of scheduled vaccination and assigned SMS timing.}\\)",
    r"(\\label{tbl-vax-ontime-timing-index})",
    r"(\\endfirsthead\\endhead)",
    r"(\\toprule)",
    sep = "\n"
  ), x = _)
cat(tab1, file = file.path(out_tabs, "vax-ontime-timing-index.tex"))

tab1_cc <- table_by_age_arm_timing(dat |> filter(cc_vax == 1)) |>
  as_latex() |>
  gsub(r"(\\toprule)", paste(
    r"(\\caption{On-time index vaccinations and vaccination timing by age of scheduled vaccination and assigned SMS timing, restricted to index vaccinations contemporaneous with control.}\\)",
    r"(\\label{tbl-vax-ontime-timing-index})",
    r"(\\endfirsthead\\endhead)",
    r"(\\toprule)",
    sep = "\n"
  ), x = _)
cat(tab1_cc, file = file.path(out_tabs, "vax-ontime-timing-index-cc.tex"))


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
    adapt_delta = 0.98
  )
  fit$save_object(file.path(out_mods, "primary-model-index.rds"))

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
} else {
  fit <- readRDS(file.path(out_mods, "primary-model-index.rds"))
  fit_cc <- readRDS(file.path(out_mods, "primary-model-index-cc.rds"))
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


# Posterior ----
tab_trt <- table_posterior_trt(drws) |>
  as_latex() |>
  gsub(r"(\\toprule)", paste(
    r"(\\caption{Posterior summary of treatment odds ratio by SMS timing and framing.}\\)",
    r"(\\label{tbl-posterior-odds-trt-index})",
    r"(\\endfirsthead\\endhead)",
    r"(\\toprule)",
    sep = "\n"
  ), x = _)
cat(tab_trt, file = file.path(out_tabs, "posterior-odds-trt-index.tex"))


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

p_or_1 <- p_arm | p_age
p_or_2 <- p_epoch | p_clinic

ggsave(
  file.path(out_figs, "vax-ontime-odds-arm-age-index.pdf"),
  p_or_1,
  device = cairo_pdf,
  dpi = 144,
  height = 4,
  width = 6
)
ggsave(
  file.path(out_figs, "vax-ontime-odds-epoch-clinic-index.pdf"),
  p_or_2,
  device = cairo_pdf,
  dpi = 144,
  height = 4,
  width = 6
)


# Contemporaneous with controls posterior ----
drws_cc <- as_draws_rvars(fit_cc$draws())
drws_cc$eta <- standat_log_cc$Xdes %**% drws_cc$beta_trt
drws_cc$lor <- drws_cc$eta - drws_cc$eta[1]
drws_cc$lor_age <- standat_log_cc$Wdes %**% drws_cc$beta_age
drws_cc$lor_age <- drws_cc$lor_age - drws_cc$lor_age[4]
drws_cc$beta_trt_c <- get_design()$Q %**% drws_cc$beta_trt
drws_cc$beta_me <- get_design()$Xmain %**% drws_cc$beta_trt_c
drws_cc_sub <- resample_draws(drws_cc, ndraws = 500)


tab_trt <- table_posterior_trt(drws_cc) |>
  as_latex() |>
  gsub(r"(\\toprule)", paste(
    r"(\\caption{Posterior summary of treatment odds ratio by SMS timing and framing.}\\)",
    r"(\\label{tbl-posterior-odds-trt-index-cc})",
    r"(\\endfirsthead\\endhead)",
    r"(\\toprule)",
    sep = "\n"
  ), x = _)
cat(tab_trt, file = file.path(out_tabs, "posterior-odds-trt-index-cc.tex"))


p_arm <- bind_cols(
  arm_labels,
  as_tibble(drws_cc["lor"])
) |>
  ggplot(aes(xdist = exp(lor), y = frm_fac)) +
  facet_grid(tim_fac ~ ., scales = "free_y", space = "free_y", switch = "y") +
  stat_pointinterval(.width = c(0.8, 0.95), point_size = 1.5) +
  geom_vline(xintercept = 1, linetype = 2) +
  labs(x = "SMS effect (odds ratio, log-scale)", y = "Assigned SMS arm") +
  scale_y_discrete(limits = rev) +
  scale_x_continuous(trans = "log10", breaks = c(0.5, 0.66, 0.8, 1, 1.25, 1.5, 2)) +
  theme(strip.placement = "outside", panel.border = element_rect(fill = NA))

p_age <- bind_cols(
  age_label,
  as_tibble(drws_cc["lor_age"])
) |>
  ggplot(aes(xdist = exp(lor_age), y = age_lab)) +
  stat_pointinterval(.width = c(0.8, 0.95), point_size = 1.5) +
  geom_vline(xintercept = 1, linetype = 2) +
  labs(x = "Age effect (odds ratio, log-scale)", y = "Age of scheduled vaccination (months)") +
  scale_y_discrete(limits = rev) +
  scale_x_continuous(trans = "log10", breaks = c(0.25, 0.5, 0.66, 1, 1.5, 2, 4))

p_epoch <- bind_cols(
  epoch_label_cc,
  as_tibble(drws_cc["gamma_epoch"])
) |>
  ggplot(aes(xdist = exp(gamma_epoch), y = epoch_lab)) +
  stat_pointinterval(.width = c(0.8, 0.95), point_size = 1.5) +
  geom_vline(xintercept = 1, linetype = 2) +
  labs(x = "Epoch effect (odds ratio, log-scale)", y = "Epoch date range") +
  scale_y_discrete(limits = rev) +
  scale_x_continuous(trans = "log10", breaks = c(0.5, 0.66, 0.8, 1, 1.25, 1.5, 2, 4))

p_clinic <- bind_cols(
  clinic_label_cc,
  as_tibble(drws_cc["gamma_clinic"])
) |>
  ggplot(aes(xdist = exp(gamma_clinic), y = clinic_lab)) +
  stat_pointinterval(.width = c(0.8, 0.95), point_size = 1.5) +
  geom_vline(xintercept = 1, linetype = 2) +
  labs(x = "Clinic effect (odds ratio, log-scale)", y = "Clinic code") +
  scale_y_discrete(limits = rev) +
  scale_x_continuous(trans = "log10", breaks = c(0.2, 0.5, 1, 2, 5))

p_or_1 <- p_arm | p_age
p_or_2 <- p_epoch | p_clinic

ggsave(
  file.path(out_figs, "vax-ontime-odds-arm-age-index-cc.pdf"),
  p_or_1,
  device = cairo_pdf,
  dpi = 144,
  height = 4,
  width = 6
)
ggsave(
  file.path(out_figs, "vax-ontime-odds-epoch-clinic-index-cc.pdf"),
  p_or_2,
  device = cairo_pdf,
  dpi = 144,
  height = 4,
  width = 6
)



# Posterior predictive ----
posterior_predict <- function(drws, standat, ndrws = 500) {
  drws_sub <- resample_draws(drws, ndraws = ndrws)
  eta <- with(drws, {
    drop(
      standat$Xdes[standat$arm, ] %**% beta_trt +
        standat$Wdes[standat$age, ] %**% beta_age +
        gamma_clinic[standat$clinic] + gamma_epoch[standat$epoch]
    )
  })
  p <- rfun(plogis)(eta)
  yppc <- rfun(rbinom)(length(standat$n), standat$n, p)
  return(yppc)
}

cf_prediction <- function(drws, arm, ndrws = 500) {
  drws_sub <- resample_draws(drws, ndraws = ndrws)
  eta <- with(drws_sub, {
    drop(
      standat_log$Xdes[rep(arm, standat_log$N), ] %**% beta_trt +
        standat_log$Wdes[standat_log$age, ] %**% beta_age +
        gamma_clinic[standat_log$clinic] + gamma_epoch[standat_log$epoch]
    )
  })
  p <- rfun(plogis)(eta)
  yppc <- rfun(rbinom)(nrow(dat_log), standat_log$n, p)
  return(yppc)
}

ppc_summary <- function(dat, ...) {
  grp <- quos(...)
  ppc <- dat |>
    group_by(!!!grp) |>
    summarise(
      n = sum(n),
      y = sum(y),
      p = y / n,
      y_ppc = rvar_sum(yppc),
      p_ppc = y_ppc / n
    )
  return(ppc)
}

ppc_plot <- function(dat, var) {
  var <- enquo(var)
  ppc <- ppc_summary(dat, !!var)
  ppc |>
    ggplot(aes(xdist = p_ppc, y = !!var)) +
    stat_interval(size = 2) +
    geom_point(aes(x = p), colour = "red", shape = 21, size = 2) +
    labs(x = "Proportion with on time vaccination")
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
  file.path(out_figs, "vax-ontime-postpred-index.pdf"),
  g,
  device = cairo_pdf,
  dpi = 144,
  height = 5,
  width = 6
)

yppc_cc <- posterior_predict(drws_cc_sub, standat_log_cc)
ppc_dat_cc <- bind_cols(dat_log_cc, tibble(yppc = yppc_cc)) |>
  mutate(
    control = factor(control, levels = c(0, 1), labels = c("Intervention", "Control")),
    age = factor(age, labels = age_label$age_lab),
    clinic = fct_rev(factor(clinic, labels = clinic_label_cc$clinic_lab)),
    epoch = factor(epoch, label = epoch_label_cc$epoch_lab)
  )
p1 <- ppc_plot(ppc_dat_cc, arm) + labs(y = "Arm") + scale_y_continuous(breaks = 0:12)
p2 <- ppc_plot(ppc_dat_cc, age) + labs(y = "Age")
p3 <- ppc_plot(ppc_dat_cc, epoch) + labs(y = "Epoch")
p4 <- ppc_plot(ppc_dat_cc, clinic) + labs(y = "Clinic")
g1 <- (p1 | p2) +
  plot_layout(guides = "collect")
g2 <- (p3 | p4) +
  plot_layout(guides = "collect")
g <- (g1 / g2) + plot_layout(heights = c(2, 5), guides = "collect")
ggsave(
  file.path(out_figs, "vax-ontime-postpred-index-cc.pdf"),
  g,
  device = cairo_pdf,
  dpi = 144,
  height = 5,
  width = 6
)
