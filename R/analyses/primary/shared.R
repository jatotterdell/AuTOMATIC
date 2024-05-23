# Descriptive ---
plot_enrolments_total <- function(dat) {
  e_dat <- dat |>
    select(date_vax_due) |>
    summarise(n = n(), .by = date_vax_due) |>
    complete(date_vax_due = full_seq(date_vax_due, 1), fill = list(n = 0)) |>
    mutate(cn = cumsum(n))
  max_n <- max(e_dat$cn)
  e_dat_month <- dat |>
    transmute(
      year_date_vax_due = year(date_vax_due),
      month_date_vax_due = month(date_vax_due),
      mnth_days = days_in_month(date_vax_due),
      floor_date_vax_due = floor_date(date_vax_due, "month")
    ) |>
    summarise(n = n(), .by = everything()) |>
    mutate(cn = cumsum(n))
  max_n_month <- 400
  p_enrol <- e_dat |>
    ggplot() +
    geom_rect(
      data = e_dat_month,
      aes(
        xmin = floor_date_vax_due, xmax = floor_date_vax_due + mnth_days,
        ymin = 0, ymax = n
      ), colour = "white", fill = "grey70", linewidth = 0.1
    ) +
    geom_step(aes(date_vax_due, cn / max_n * max_n_month)) +
    # geom_col(aes(y = nscale)) +
    scale_x_date(
      "Date vaccination due",
      breaks = "1 month",
      limits = as_date(c("2021-02-01", "2024-04-01")),
      expand = c(0, 0)
    ) +
    scale_y_continuous("Monthly index vaccinations (bars)",
      breaks = seq(0, 400, 100),
      labels = scales::comma,
      sec.axis = sec_axis(
        ~ max_n * . / max_n_month,
        name = "Cumulative index vaccinations (line)",
        breaks = seq(0, 10000, 2500)
      )
    ) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  return(p_enrol)
}

plot_enrolments_by <- function(dat, grp, ...) {
  grp <- enquo(grp)
  e_dat <- dat |>
    select(!!grp, date_vax_due) |>
    summarise(n = n(), .by = c(!!grp, date_vax_due)) |>
    complete(!!grp, date_vax_due = full_seq(date_vax_due, 1), fill = list(n = 0)) |>
    mutate(cn = cumsum(n), .by = !!grp)
  max_n <- max(e_dat$cn)
  e_dat_month <- dat |>
    transmute(
      !!grp,
      year_date_vax_due = year(date_vax_due),
      month_date_vax_due = month(date_vax_due),
      mnth_days = days_in_month(date_vax_due),
      floor_date_vax_due = floor_date(date_vax_due, "month")
    ) |>
    summarise(n = n(), .by = everything()) |>
    mutate(cn = cumsum(n), .by = !!grp) |>
    mutate(nscale = max_n * n / max(n))
  max_n_month <- max(e_dat_month$n)
  p_enrol <- e_dat |>
    ggplot() +
    geom_rect(
      data = e_dat_month,
      aes(
        xmin = floor_date_vax_due, xmax = floor_date_vax_due + mnth_days,
        ymin = 0, ymax = n
      ), colour = "white", fill = "grey70", linewidth = 0.1
    ) +
    facet_wrap(vars(!!grp), ...) +
    geom_step(aes(date_vax_due, cn / max_n * max_n_month)) +
    scale_x_date(
      "Date vaccination due",
      breaks = "3 months",
      limits = as_date(c("2021-02-01", "2024-04-01")),
      expand = c(0, 0)
    ) +
    scale_y_continuous("Monthly index vaccinations (bars)",
      labels = scales::comma,
      sec.axis = sec_axis(
        ~ max_n * . / max_n_month,
        name = "Cumulative index vaccinations (line)"
      )
    ) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  return(p_enrol)
}


plot_allocations <- function(dat) {
  dat |>
    count(arm, month = floor_date(date_vax_due, "month")) |>
    mutate(p = n / sum(n), .by = month) |>
    ggplot(aes(month, p)) +
    geom_col(aes(fill = factor(arm)), colour = "white", linewidth = 0.25) +
    scale_x_date(
      "Month vaccination due",
      breaks = "1 month", expand = c(0, 0)
    ) +
    scale_fill_manual(
      "Arm",
      values = prismatic::color(c("black", paletteer::paletteer_c("viridis::viridis", 12)))
    ) +
    scale_y_continuous("Proportion assigned to arm", expand = c(0, 0)) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.key.size = unit(0.5, "lines"))
}



plot_vaccination_timing <- function(dat, tmin = -14, tmax = 28) {
  library(paletteer)
  cols <- paletteer_d("nord::aurora", n = 3)
  dat |>
    mutate(tt_vax_cens = if_else(tt_vax_cens > tmax | is.na(tt_vax_cens), tmax + 1, tt_vax_cens)) |>
    mutate(timing = factor(timing, labels = c("None", "-14 days", "0 days", "7 days"))) |>
    ggplot(aes(tt_vax_cens)) +
    facet_wrap(~age, scales = "free_y") +
    stat_ecdf(aes(colour = timing), geom = "step", pad = FALSE) +
    geom_vline(xintercept = c(-14, 0, 7), linetype = 2) +
    coord_cartesian(xlim = c(tmin, tmax), expand = FALSE) +
    scale_x_continuous(breaks = seq(tmin, tmax, by = 7)) +
    labs(
      y = "Cumulative proportion vaccinated",
      x = "Days to vaccination (from due date)",
      colour = "Timing"
    ) +
    scale_colour_manual(values = c("black", cols))
}


table_vaccination_on_time_1 <- function(dat) {
  dat_desc1 <- bind_rows(
    dat |>
      summarise(n = n(), y = sum(vax_rec_ot), p = y / n, .by = arm) |>
      mutate(group_label = "Intervention") |>
      rename(group = arm),
    dat |>
      summarise(n = n(), y = sum(vax_rec_ot), p = y / n, .by = timing) |>
      mutate(group_label = "Timing") |>
      rename(group = timing),
    dat |>
      summarise(n = n(), y = sum(vax_rec_ot), p = y / n, .by = framing) |>
      mutate(group_label = "Framing") |>
      rename(group = framing),
    dat |>
      summarise(n = n(), y = sum(vax_rec_ot), p = y / n) |>
      mutate(group_label = "Total"),
  ) |>
    mutate(group_label = factor(group_label, levels = c("Intervention", "Timing", "Framing", "Total"))) |>
    arrange(group_label, group)
  out <- dat_desc1 |>
    gt(rowname_col = "group", groupname_col = "group_label") |>
    fmt_number(p) |>
    fmt_number(n:y, decimals = 0)
  return(out)
}


table_vaccination_on_time_2 <- function(dat) {
  dat_desc2 <- bind_rows(
    dat |>
      summarise(n = n(), y = sum(vax_rec_ot), p = y / n, .by = age) |>
      arrange(age) |>
      mutate(group_label = "Age", age = fct_inorder(paste0(age, "m"))) |>
      rename(group = age),
    dat |>
      summarise(n = n(), y = sum(vax_rec_ot), p = y / n, .by = clinic_id) |>
      arrange(clinic_id) |>
      mutate(group_label = "Clinic") |>
      rename(group = clinic_id),
    dat |>
      summarise(n = n(), y = sum(vax_rec_ot), p = y / n) |>
      mutate(group_label = "Total"),
  ) |>
    mutate(group_label = factor(group_label, levels = c("Age", "Clinic", "Total"))) |>
    arrange(group_label)
  out <- dat_desc2 |>
    gt(rowname_col = "group", groupname_col = "group_label") |>
    fmt_number(p) |>
    fmt_number(n:y, decimals = 0)
  return(out)
}


# Models ----
posterior_predict <- function(drws, ndrws = 500) {
  drws_sub <- resample_draws(drws, ndraws = ndrws)
  eta <- with(drws_sub, {
    drop(
      standat_log$Xdes[standat_log$arm, ] %**% beta_trt +
        standat_log$Wdes[standat_log$age, ] %**% beta_age +
        gamma_clinic[standat_log$clinic] + gamma_epoch[standat_log$epoch]
    )
  })
  p <- rfun(plogis)(eta)
  yppc <- rfun(rbinom)(nrow(dat_log), standat_log$n, p)
  return(yppc)
}

cf_prediction <- function(drw, arm) {
  eta <- with(drw, {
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
    stat_interval() +
    geom_point(aes(x = p), colour = "red", shape = 21, size = 3)
}
