process_tte_data <- function() {
  dat_all <<- qread(file.path(Sys.getenv("AUTOMATIC_RDS"), "data-analysis.qs"))

  arm_labels <<- get_intervention_map() |>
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

  dat_all <<- left_join(dat_all, arm_labels, by = c("rand" = "randomisation_outcome"))

  dat <<- dat_all |>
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

  dat_cc <<- dat_all |>
    filter(vax_first, cc_vax == 1) |>
    filter(row_number() == 1, .by = parent_id) |>
    arrange(date_vax_due) |>
    mutate(
      id = seq_len(n()),
      agegrp = as.numeric(factor(age)),
      clinic = as.numeric(factor(clinic_id)),
      epoch = as.numeric(max(date_vax_due) - date_vax_due) %/% 28 + 1
    ) |>
    mutate(epoch = if_else(epoch > 12, 12, epoch))

  tte_seq <<- seq(-28, 28, 1)
  tte_seq_id <<- expand_grid(id = dat$id, time = tte_seq)
  tte_limit <<- 28
  tte_int <<- c(-14, 0, 7)

  dat_tte <<- dat |>
    select(id, arm, control, framing, timing, agegrp, clinic, epoch, vax_rec_ot, tt_vax_cens) |>
    mutate(
      age = agegrp,
      event = vax_rec_ot,
      ttec = if_else(is.na(tt_vax_cens), tte_limit, pmin(tt_vax_cens, tte_limit))
    ) |>
    right_join(tte_seq_id, by = "id") |>
    filter(time <= ttec) |>
    mutate(y = as.integer(ttec == time) * event) |>
    group_by(arm, age, control, framing, timing, clinic, epoch, time) |>
    summarise(n = n(), y = sum(y), .groups = "drop")

  dat_tte_cc <<- dat_cc |>
    select(id, arm, control, framing, timing, agegrp, clinic, epoch, vax_rec_ot, tt_vax_cens) |>
    mutate(
      age = agegrp,
      event = vax_rec_ot,
      ttec = if_else(is.na(tt_vax_cens), tte_limit, pmin(tt_vax_cens, tte_limit))
    ) |>
    right_join(tte_seq_id, by = "id") |>
    filter(time <= ttec) |>
    mutate(y = as.integer(ttec == time) * event) |>
    group_by(arm, age, control, framing, timing, clinic, epoch, time) |>
    summarise(n = n(), y = sum(y), .groups = "drop")

  clinic_label <<- dat |>
    select(clinic, clinic_id) |>
    distinct() |>
    arrange(clinic) |>
    rename(clinic_lab = clinic_id)
  clinic_label_cc <<- dat_cc |>
    select(clinic, clinic_id) |>
    distinct() |>
    arrange(clinic) |>
    rename(clinic_lab = clinic_id)

  age_label <<- dat |>
    select(agegrp, age) |>
    distinct() |>
    arrange(age) |>
    rename(age_lab = age) |>
    mutate(age_lab = fct_inorder(paste0(age_lab, "m")))

  epoch_label <<- dat |>
    select(epoch, date_vax_due) |>
    mutate(date_vaccine_due = as_date(date_vax_due)) |>
    summarise(min_date = min(date_vax_due), max_date = max(date_vax_due), .by = epoch) |>
    arrange(epoch) |>
    unite("epoch_lab", min_date, max_date, sep = " - ")
  epoch_label_cc <<- dat_cc |>
    select(epoch, date_vax_due) |>
    mutate(date_vaccine_due = as_date(date_vax_due)) |>
    summarise(min_date = min(date_vax_due), max_date = max(date_vax_due), .by = epoch) |>
    arrange(epoch) |>
    unite("epoch_lab", min_date, max_date, sep = " - ")

  return(NULL)
}


make_standata_prespecified <- function(dat, tt = 29, tte_seq, k = 10) {
  timings <- get_intervention_map()$timing
  timings[1] <- 1

  sm <- smoothCon(s(t, k = k),
    data = data.frame(t = tte_seq),
    absorb.cons = TRUE,
    diagonal.penalty = TRUE,
    modCon = 3
  )[[1]]
  ss <- smooth2random(sm, "", type = 2)
  s <- ss$rand$Xr
  x <- ss$Xf

  Xdes <- lapply(
    1:13,
    function(i) {
      cbind(
        1,
        kronecker(tte_seq >= tte_int[timings[i]], get_design()$X[i, -1, drop = FALSE]),
        x
      )
    }
  )
  Wdes <- get_design()$W
  Zdes <- s

  X <- do.call(rbind, lapply(seq_len(nrow(dat)), function(i) {
    Xdes[[dat$arm[i] + 1]][dat$time[i] + tt, ]
  }))
  W <- Wdes[dat$age, ]
  Z <- Zdes[dat$time + tt, ]

  return(
    list(
      N = nrow(X),
      ncX = ncol(X),
      ncW = ncol(W),
      ncZ = ncol(Z),
      nrX = nrow(Xdes[[1]]),
      nrZ = nrow(Zdes),
      nrW = nrow(Wdes),
      nsW = 6,
      nsX = 13,
      S = ncol(s),
      M_clinic = max(dat$clinic),
      M_epoch = max(dat$epoch),
      arm = dat$arm,
      age = dat$age,
      time = dat$time,
      y = dat$y,
      n = dat$n,
      X = X,
      W = W,
      Z = Z,
      Xdes = Xdes,
      Wdes = Wdes,
      Zdes = Zdes,
      clinic = dat$clinic,
      epoch = dat$epoch,
      s = s,
      sd_trt = c(2.5, rep(1, 12), 10),
      sd_age = rep(2.5, 5),
      sd_clinic = 1,
      sd_epoch = 1,
      sd_time = 10
    )
  )
}
