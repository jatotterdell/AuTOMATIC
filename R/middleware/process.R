# AuTOMATIC process sequence -----------------------------

# Prepare interim log if does not exist -------------
if(!file.exists(int_log_path)) {
  init_interim_log(int_log_path)
}

# Get interim log information ----
interim_log      <- read_interim_log(int_log_path)
last_interim     <- dplyr::pull(tail(interim_log, 1), interim_num)
interim_dates    <- dplyr::pull(interim_log, interim_date)
next_interim_sch <- last_interim + 1
still_active     <- as.integer(!(interim_log %>%
  filter(row_number() == n()) %>%
  select(starts_with("inactive")) %>%
  as.integer()))
prev_alloc       <- interim_log %>%
  filter(row_number() == n()) %>%
  select(starts_with("alloc_prob")) %>%
  as.numeric()

# Get current data ----
dat_raw       <- read_raw_data(raw_dat_path)

# If there is no data it must be the start of trial, write initial allocation sequence ----
if(nrow(dat_raw) == 0 & !file.exists(paste0(alloc_seq_dir, "Sequence_0_Allocation.csv"))) {

  warning("No data. Creating initial allocation sequence.")
  seeds <- get_interim_seeds(interim = 1)
  alloc_seq <- generate_allocation_sequence(
    3000,
    get_trial_params()$init_allocations,
    as.integer(seeds["alloc_seed"]))

  write_allocation_sequence(paste0(alloc_seq_dir, "Sequence_0_Allocation.csv"), alloc_seq, 0)
  quit(status = interim_completed_exit_code)
}

# Generate the relevant datasets ----

# First pass
dat_ordered   <- get_ordered_dat(dat_raw)
dat_processed <- get_processed_data(dat_ordered, ref_date = refdate)
dat_index     <- get_index_data(dat_processed)
dat_index     <- dedup_index_records(dat_index, dat_raw)
# Exclude participants who receive index vax more than 14 days prior to due date (should only ever occur for 2 month vaccine).
dat_excl      <- dat_index %>% filter(current_eligible_vaccination == 2, adm_m_due < -14) %>%
  select(parent_id, child_id, vaxseq) %>%
  mutate(exclude = 1)
# Second pass to apply exclusion of 2 month vax administered < -14 days
dat_ordered_excl   <- dat_ordered %>%
  left_join(dat_excl, by = c("parent_id", "child_id", "vaxseq")) %>%
  filter(is.na(exclude))
dat_processed_excl <- get_processed_data(dat_ordered_excl, refdate)
dat_index          <- get_index_data(dat_processed_excl)
# De-duplicate the index records
dat_index <- dedup_index_records(dat_index, dat_raw)
# Apply filter to sites where Medical Directory
# issue was present June 2022 to November 2022
dat_index <- filter_missing_index_receipts(dat_index)
# Identify records which are past the due date
dat_pastdue        <- get_past_due_data(dat_index)
dat_optout         <- suppressWarnings(dat_raw %>%
  select(parent_id, opted_out) %>%
  group_by(parent_id) %>%
  summarise(
    opted_out = max(opted_out, na.rm = TRUE), .groups = "drop") %>%
  mutate(opted_out = if_else(opted_out == -Inf, 0, 1)) %>%
  summarise(n = n(), y = sum(opted_out, na.rm = T), p = y / n))

# Summarise the state of the trial ----
n_index          <- nrow(dat_index)
n_index_past_due <- nrow(dat_pastdue)
n_index_by_trt   <- dat_pastdue %>% group_by(arm) %>% summarise(n = n(), .groups = "drop") %>% pull(n)
n_total_vax      <- dat_raw %>%
  group_by(child_id, current_eligible_vaccination) %>%
  filter(!is.na(current_eligible_vaccination)) %>%
  dplyr::count() %>%
  nrow()
interim_num    <- findInterval(n_index_past_due, get_interim_schedule()$interim_n) - 1
is_interim_due <- interim_num > last_interim
is_final       <- interim_num == max(get_interim_schedule()$interim_num)


# If it's last day of the month, create accrual tables/figures for monitoring ----
if(todays_date == lom(todays_date)) {

  warning("Last of month - generating accrual output.")

  monitor_dir <- gsub("-", "", paste0("/data/output_files/monitor_", todays_date))
  if(!dir.exists(monitor_dir)) {
    dir.create(monitor_dir)
  }

  # Write data
  readr::write_csv(dat_processed, paste0(monitor_dir, "/dat_", gsub("-", "", todays_date), ".csv"))
  readr::write_csv(dat_index, paste0(monitor_dir, "/dat_index_", gsub("-", "", todays_date), ".csv"))
  p_accr <- plot_accrual(dat_index, todays_date)
  ggsave(paste0(monitor_dir, "/overall_accrual.pdf"), p_accr, width = 5, height = 3.5)

  clinics <- unique(dat_index$clinic_id)
  for(z in clinics) {
    p_clin <- plot_clinic_accrual(dat_index, z, todays_date)
    ggsave(paste0(monitor_dir, "/clinic_accrual_", z, ".pdf"), p_clin, width = 5, height = 3.5)
  }

}


# If interim is due, update allocations, active status, and generate interim report ----
if(is_interim_due) {

  warning(paste("Interim is due\nCurrent index vaccinations past due:", n_index_past_due))

  interim_dir <- sprintf("/data/output_files/interim_%02d", interim_num)

  if(!dir.exists(interim_dir)) {
    dir.create(interim_dir)
  }

  # Write data used for interim analysis ----
  readr::write_csv(dat_processed, paste0(interim_dir, "/dat_interim_", interim_num, ".csv"))
  readr::write_csv(dat_index, paste0(interim_dir, "/dat_index_interim_", interim_num, ".csv"))

  # Prepare the data for modelling
  dat_log <- get_logistic_regression_data(dat_pastdue)
  mod_log <- rstan::stan_model(file = log_mod_path)
  standat_log <- make_stan_data_logistic(dat_log)

  interim_seeds <- get_interim_seeds(interim = interim_num + 1)

  # PRIMARY MODEL  ----
  #====================#

  ad_log <- 0.95
  fit_log <- rstan::sampling(
    mod_log,
    data = standat_log,
    seed = as.integer(interim_seeds[2]),
    chains = n_chains,
    iter = n_warmup + n_samples,
    warmup = n_warmup,
    refresh = 0,
    control = list(adapt_delta = ad_log),
    sample_file = paste0(interim_dir, "/fit_log_samples.csv"),
    diagnostic_file = paste0(interim_dir, "/fit_log_diagnostic.csv"))
  # If divergent transitions, increase adapt_delta ----
  if(get_num_divergent(fit_log) > 1) {
    warning("fit_log had multiple divergent transitions, increasing adapt_delta to 0.995")
    ad_log <- 0.995
    fit_log <- rstan::sampling(
      mod_log,
      data = standat_log,
      seed = as.integer(interim_seeds[2]),
      chains = n_chains,
      iter = n_warmup + n_samples,
      warmup = n_warmup,
      control = list(adapt_delta = ad_log),
      sample_file = paste0(interim_dir, "/fit_log_samples.csv"),
      diagnostic_file = paste0(interim_dir, "/fit_log_diagnostic.csv"))
  }
  mon_log <- monitor(fit_log)
  # If Tail ESS < 1000, increase number of draws ----
  if(min(mon_log$Tail_ESS) < 1e3) {
    warning("fit_log tail ESS < 1e3 for at least one parameter, increasing iterations from 2,500 to 5,000 per chain")
    fit_log <- rstan::sampling(
      mod_log,
      data = standat_log,
      seed = as.integer(interim_seeds[2]),
      chains = n_chains,
      iter = 2*(n_warmup + n_samples),
      warmup = 2*n_warmup,
      control = list(adapt_delta = ad_log),
      sample_file = paste0(interim_dir, "/fit_log_samples.csv"),
      diagnostic_file = paste0(interim_dir, "/fit_log_diagnostic.csv"))
  }

  # Save model data and design for use in external report ----
  saveRDS(standat_log, paste0(interim_dir, "/standat_log.rds"))
  saveRDS(get_design(), paste0(interim_dir, "/design.rds"))

    # Posterior quantities for adaptations ----
  beta_trt   <- as.matrix(fit_log, "beta_trt")
  mu_trt     <- beta_trt %*% t(get_design()$X)
  ctr_trt    <- mu_trt[, -1] - mu_trt[, 1]
  var_trt    <- colVars(mu_trt[, -1])
  pr_sup     <- prob_best(mu_trt[, -1])
  pr_eff     <- colMeans2(ctr_trt > 0)
  pr_avg_eff <- mean(beta_trt[, 2] > 0)
  pr_sup_act <- rep(0, 12)
  pr_sup_act[still_active[-1] == 1] <- prob_best(mu_trt[, -1][, still_active[-1] == 1])

  is_sup     <- pr_sup_act > get_trial_params()$superior_threshold(n_index_past_due)
  is_eff     <- pr_eff > get_trial_params()$effective_threshold(n_index_past_due)
  is_hrm     <- pr_eff < get_trial_params()$harmful_threshold(n_index_past_due)
  is_avg_eff <- pr_avg_eff > get_trial_params()$effective_threshold(n_index_past_due)
  is_avg_hrm <- pr_avg_eff < get_trial_params()$harmful_threshold(n_index_past_due)

  # Update active arms ----
  active <- still_active
  active[-1][is_hrm] <- 0
  active[1] <- (!(any(is_eff)  | is_avg_eff)) & still_active[1]
  if(!any(active[-1] == 1)) active[1] <- 1
  active <- as.integer(active)
  inactive <- as.integer(!active)

  # Update allocation ratios ----
  alloc_prob <- brar(pr_sup_act, n_index_by_trt[-1], var_trt, inactive, get_trial_params()$fix_ctrl_alloc)

  # Update active arms and allocation ratios ----
  warning("Writing new allocation sequence.")
  alloc_seq <- generate_allocation_sequence(n_randlist, alloc_prob, as.integer(interim_seeds[1]))
  write_allocation_sequence(paste0(alloc_seq_dir, "Sequence_", interim_num, "_Allocation.csv"), alloc_seq, interim_num)

  # Update interim log ----
  warning("Interim complete. Updating interim log.")
  update_interim_log(int_log_path, todays_date, interim_num, n_index_past_due, n_index, alloc_prob, inactive)

  quit(status = interim_completed_exit_code)

} else {

  warning(paste("Interim not due\nCurrent index sample size:", n_index_past_due))
  quit(status = 0)

}
