# Arms ----

# The arm numbers in SmartVax correspond to the numbering in the protocol.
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

dat_rnd_lst <- dplyr::tibble(
  rand_list_id = 1:17,
  rand_list_start = as.Date(c(
    "2021-01-14",
    "2021-08-18",
    "2021-10-09",
    "2021-12-18",
    "2022-02-10",
    "2022-03-29",
    "2022-05-19",
    "2022-06-28",
    "2022-08-10",
    "2022-09-22",
    "2022-11-25",
    "2023-01-08",
    "2023-02-24",
    "2023-04-21",
    "2023-06-24",
    "2023-08-23",
    "2023-11-04"
  ))
)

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
      breaks = "2 months",
      limits = as_date(c("2021-02-01", "2024-04-01")),
      expand = c(0, 0)
    ) +
    scale_y_continuous("Monthly index\nvaccinations(bars)",
      breaks = seq(0, 400, 100),
      labels = scales::comma,
      sec.axis = sec_axis(
        ~ max_n * . / max_n_month,
        name = "Cumulative index\nvaccinations(line)",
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
      breaks = "4 months",
      limits = as_date(c("2021-02-01", "2024-04-01")),
      expand = c(0, 0)
    ) +
    scale_y_continuous("Monthly index\nvaccinations (bars)",
      labels = scales::comma,
      sec.axis = sec_axis(
        ~ max_n * . / max_n_month,
        name = "Cumulative index\nvaccinations (line)"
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


plot_sms_receipts <- function(dat) {
  dat |>
    summarise(
      n = n(),
      y = sum(!is.na(date_sms_rec)),
      p = y / n,
      .by = c(age, tim_fac)
    ) |>
    arrange(age) |>
    mutate(age = fct_inorder(paste0(age, "m"))) |>
    ggplot(aes(age, p)) +
    facet_wrap(~tim_fac) +
    geom_col() +
    labs(
      x = "Age of scheduled vaccination (months)",
      y = "Proportion with SMS receipt date"
    ) +
    ylim(0, 1)
}


plot_sms_receipts_type <- function(dat) {
  dat |>
    select(
      age, arm, tim_fac, sms_time, date_sms_due, date_sms_rec, date_vax_due, date_vax_rec, tt_vax_cens
    ) |>
    filter(arm != 0) |>
    mutate(
      sms_result = case_when(
        !is.na(date_sms_rec) ~ 1,
        tt_vax_cens <= sms_time ~ 2,
        TRUE ~ 3
      ),
      sms_result_fac = factor(
        sms_result,
        levels = c(3, 2, 1),
        labels = c("No SMS record", "Vaccinated before SMS due", "SMS received")
      )
    ) |>
    count(age, tim_fac, sms_result_fac) |>
    mutate(p = n / sum(n), .by = c(age, tim_fac)) |>
    ggplot(aes(fct_inorder(paste0(age, "m")), p)) +
    facet_wrap(~tim_fac) +
    geom_col(aes(fill = sms_result_fac)) +
    scale_fill_paletteer_d("nord::aurora") +
    labs(x = "Age of scheduled vaccination (months)", y = "Cumulative proportion", fill = "SMS receipt")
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
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
    labs(
      y = "Cumulative proportion\nvaccinated",
      x = "Days to vaccination (from due date)",
      colour = "Timing"
    ) +
    scale_colour_manual(values = c("black", cols))
}


plot_vaccination_on_time <- function(dat) {
  dat_ctr <- dat |>
    summarise(
      n = n(),
      y = sum(vax_rec_ot),
      p = y / n,
      .by = c(age, ctrl)
    ) |>
    arrange(age, ctrl) |>
    mutate(xmin = if_else(ctrl == 1, -0.5, 0.5), xmax = if_else(ctrl == 1, 0.5, 12.5))
  dat_arm <- dat |>
    summarise(
      n = n(),
      y = sum(vax_rec_ot),
      p = y / n,
      .by = c(age, arm)
    )
  ggplot(dat_arm, aes(arm, p)) +
    facet_wrap(~age) +
    geom_point() +
    geom_segment(data = dat_ctr, aes(y = p, yend = p, x = xmin, xend = xmax)) +
    ylim(0, 1)
}


plot_vaccination_ontime_age_trends <- function(dat) {
  pdat <- dat |>
    group_by(
      agegrp = factor(age, labels = c("2m", "4m", "6m", "12m", "18m", "48m")),
      mnth = floor_date(date_vax_due, "month")
    ) |>
    summarise(
      n = n(),
      y = sum(vax_rec_ot),
      p = y / n()
    ) |>
    ungroup() |>
    mutate(m = as.numeric(mnth) - max(as.numeric(mnth))) |>
    nest(dat = c(mnth, m, n, y, p)) |>
    mutate(
      fit = map(dat, ~ mgcv::gam(cbind(y, n - y) ~ s(m, k = 10), data = ., family = binomial)),
      ppred = map(fit, ~ predict(., type = "response"))
    ) |>
    unnest(c(dat, ppred)) |>
    mutate(
      ypred = 200 * ppred,
      yobs = 200 * p,
      .by = agegrp
    )
  ggplot(pdat, aes(mnth)) +
    facet_wrap(~agegrp) +
    geom_col(aes(y = n), fill = "grey80", colour = "grey80") +
    geom_col(aes(y = y), fill = "grey20", colour = "grey20") +
    geom_line(aes(y = ypred)) +
    geom_point(aes(y = yobs), size = 1) +
    scale_y_continuous(
      "Number due and vaccinated on time (bars)",
      limits = c(0, 200),
      sec.axis = sec_axis(~ . / 200, name = "Proportion vaccinated on time (points and line)")
    ) +
    scale_x_date("Month vaccination due", breaks = "4 months") +
    theme(
      panel.grid.major.x = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
}

plot_vaccination_ontime_clinic_trends <- function(dat) {
  pdat <- dat |>
    group_by(
      clinic_id,
      mnth = floor_date(date_vax_due, "month")
    ) |>
    summarise(
      n = n(),
      y = sum(vax_rec_ot),
      p = y / n()
    ) |>
    ungroup() |>
    mutate(m = as.numeric(mnth) - max(as.numeric(mnth))) |>
    nest(dat = c(mnth, m, n, y, p)) |>
    mutate(
      fit = map(dat, ~ mgcv::gam(cbind(y, n - y) ~ s(m, k = 5), data = ., family = binomial)),
      ppred = map(fit, ~ predict(., type = "response"))
    ) |>
    unnest(c(dat, ppred)) |>
    mutate(
      ypred = 100 * ppred,
      yobs = 100 * p,
      .by = clinic_id
    )
  ggplot(pdat, aes(mnth)) +
    facet_wrap(~clinic_id, ncol = 4) +
    geom_col(aes(y = n), fill = "grey80", colour = "grey80") +
    geom_col(aes(y = y), fill = "grey20", colour = "grey20") +
    geom_line(aes(y = ypred)) +
    geom_point(aes(y = yobs), size = 1) +
    scale_y_continuous(
      "Number due and vaccinated on time (bars)",
      limits = c(0, 100),
      sec.axis = sec_axis(~ . / 100, name = "Proportion vaccinated on time (points and line)")
    ) +
    scale_x_date("Month vaccination due", breaks = "4 months") +
    theme(
      panel.grid.major.x = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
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


table_by_age_arm_timing <- function(dat) {
  tdat <- dat |>
    arrange(age) |>
    group_by(age = fct_inorder(paste0(age, " months")), Timing = tim_fac) |>
    summarise(
      "Assigned\n " = n(),
      "Vaccinated on time" = sprintf(
        "%s (%.2f)",
        prettyNum(sum(vax_rec_ot, na.rm = TRUE), big.mark = ","),
        mean(vax_rec_ot, na.rm = TRUE)
      ),
      "[-28, -14)" = sprintf(
        "%s (%.2f)",
        prettyNum(sum(tt_vax_cens >= -28 & tt_vax_cens < -14 & vax_rec_ot == 1, na.rm = TRUE), big.mark = ","),
        mean(tt_vax_cens >= -28 & tt_vax_cens < -14 & vax_rec_ot == 1, na.rm = TRUE)
      ),
      "[-14, 0)" = sprintf(
        "%s (%.2f)",
        prettyNum(sum(tt_vax_cens >= -14 & tt_vax_cens < 0 & vax_rec_ot == 1, na.rm = TRUE), big.mark = ","),
        mean(tt_vax_cens >= -14 & tt_vax_cens < 0 & vax_rec_ot == 1, na.rm = TRUE)
      ),
      "[0, 7)" = sprintf(
        "%s (%.2f)",
        prettyNum(sum(tt_vax_cens >= 0 & tt_vax_cens < 7 & vax_rec_ot == 1, na.rm = TRUE), big.mark = ","),
        mean(tt_vax_cens >= 0 & tt_vax_cens < 7 & vax_rec_ot == 1, na.rm = TRUE)
      ),
      "[7, 28]" = sprintf(
        "%s (%.2f)",
        prettyNum(sum(tt_vax_cens >= 7 & vax_rec_ot == 1, na.rm = TRUE), big.mark = ","),
        mean(tt_vax_cens >= 7 & vax_rec_ot == 1, na.rm = TRUE)
      ),
      .groups = "drop"
    )
  tdat |>
    gt(groupname_col = "age", row_group_as_column = TRUE) |>
    tab_spanner(label = "Vaccination timing (days)", columns = 5:8) |>
    cols_align("right") |>
    tab_options(table.font.size = "10px", latex.use_longtable = TRUE)
}

table_by_age_arm_timing_framing <- function(dat) {
  tdat <- dat |>
    arrange(age) |>
    group_by(age = fct_inorder(paste0(age, " months")), Timing = tim_fac, Framing = frm_fac) |>
    summarise(
      "Assigned\n " = n(),
      "Vaccinated on time" = sprintf(
        "%i (%.2f)",
        sum(vax_rec_ot, na.rm = TRUE),
        mean(vax_rec_ot, na.rm = TRUE)
      ),
      "[-28, -14)" = sprintf(
        "%i (%.2f)",
        sum(tt_vax_cens >= -28 & tt_vax_cens < -14 & vax_rec_ot == 1, na.rm = TRUE),
        mean(tt_vax_cens >= -28 & tt_vax_cens < -14 & vax_rec_ot == 1, na.rm = TRUE)
      ),
      "[-14, 0)" = sprintf(
        "%i (%.2f)",
        sum(tt_vax_cens >= -14 & tt_vax_cens < 0 & vax_rec_ot == 1, na.rm = TRUE),
        mean(tt_vax_cens >= -14 & tt_vax_cens < 0 & vax_rec_ot == 1, na.rm = TRUE)
      ),
      "[0, 7)" = sprintf(
        "%i (%.2f)",
        sum(tt_vax_cens >= 0 & tt_vax_cens < 7 & vax_rec_ot == 1, na.rm = TRUE),
        mean(tt_vax_cens >= 0 & tt_vax_cens < 7 & vax_rec_ot == 1, na.rm = TRUE)
      ),
      "[7, 28]" = sprintf(
        "%i (%.2f)",
        sum(tt_vax_cens >= 7 & vax_rec_ot == 1, na.rm = TRUE),
        mean(tt_vax_cens >= 7 & vax_rec_ot == 1, na.rm = TRUE)
      ),
      .groups = "drop"
    )
  tdat |>
    gt(groupname_col = "age", row_group_as_column = TRUE) |>
    tab_spanner(label = "Vaccination timing (days)", columns = 5:8) |>
    cols_align("right") |>
    tab_options(table.font.size = "10px", latex.use_longtable = TRUE)
}


table_by_age_arm <- function(dat) {
  tdat <- dat |>
    arrange(age) |>
    group_by(age = fct_inorder(paste0(age, " months")), Arm = arm_fac) |>
    summarise(
      "Assigned\n " = n(),
      "Vaccinated on time" = sprintf("%i (%.2f)", sum(vax_rec_ot, na.rm = TRUE), mean(vax_rec_ot, na.rm = TRUE)),
      "[-28, -14)" = sprintf(
        "%i (%.2f)",
        sum(tt_vax_cens >= -28 & tt_vax_cens < -14 & vax_rec_ot == 1, na.rm = TRUE),
        mean(tt_vax_cens >= -28 & tt_vax_cens < -14 & vax_rec_ot == 1, na.rm = TRUE)
      ),
      "[-14, 0)" = sprintf(
        "%i (%.2f)",
        sum(tt_vax_cens >= -14 & tt_vax_cens < 0 & vax_rec_ot == 1, na.rm = TRUE),
        mean(tt_vax_cens >= -14 & tt_vax_cens < 0 & vax_rec_ot == 1, na.rm = TRUE)
      ),
      "[0, 7)" = sprintf(
        "%i (%.2f)",
        sum(tt_vax_cens >= 0 & tt_vax_cens < 7 & vax_rec_ot == 1, na.rm = TRUE),
        mean(tt_vax_cens >= 0 & tt_vax_cens < 7 & vax_rec_ot == 1, na.rm = TRUE)
      ),
      "[7, 28]" = sprintf(
        "%i (%.2f)",
        sum(tt_vax_cens >= 7 & vax_rec_ot == 1, na.rm = TRUE),
        mean(tt_vax_cens >= 7 & vax_rec_ot == 1, na.rm = TRUE)
      ),
      .groups = "drop"
    )
  tdat |>
    gt(groupname_col = "age", row_group_as_column = TRUE) |>
    tab_spanner(label = "Vaccination timing (days)", columns = 5:8) |>
    cols_align("right") |>
    tab_options(table.font.size = "10px", latex.use_longtable = TRUE)
}


# Models ----
table_posterior_trt <- function(drws) {
  tibble(arm = 0:12, posterior = exp(drop(drws[["lor"]]))) |>
    right_join(arm_labels, by = "arm") |>
    mutate(
      Arm = arm,
      mean = mean(posterior),
      sd = sd(posterior),
      median = median(posterior),
      lo = quantile(posterior, probs = 0.025)[1, ],
      hi = quantile(posterior, probs = 0.975)[1, ],
      pr = Pr(posterior > 1),
      pr_max = sapply(1:13, \(x) E(rfun(which.max)(posterior) == x))
    ) |>
    select(tim_fac, frm_fac, Arm, mean, sd, median, lo, hi, pr, pr_max) |>
    gt(groupname_col = "tim_fac", rowname_col = "frm_fac") |>
    fmt_number(c(mean, sd, median, lo, hi, pr, pr_max), decimals = 2) |>
    fmt_number(pr, decimals = 3) |>
    cols_align("right") |>
    cols_align("left", columns = 1:2) |>
    tab_stub_indent(everything(), indent = 2) |>
    cols_merge_uncert(mean, sd) |>
    cols_merge(c(median, lo, hi), pattern = "{1}, ({2}, {3})") |>
    cols_label(
      mean = "Mean ± Std.",
      median = "Median (95% CrI)",
      pr = "Pr(>1)",
      pr_max = "Pr(max)"
    ) |>
    tab_options(table.font.size = "10px", latex.use_longtable = TRUE)
}


posterior_predict <- function(drws, standat) {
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


cf_prediction <- function(drws, arm) {
  eta <- with(drws, {
    drop(
      standat_log$Xdes[rep(arm, standat_log$N), ] %**% beta_trt +
        standat_log$Wdes[standat_log$age, ] %**% beta_age +
        gamma_clinic[standat_log$clinic] + gamma_epoch[standat_log$epoch]
    )
  })
  p <- rfun(plogis)(eta)
  yppc <- rfun(rbinom)(nrow(dat_log), standat_log$n, p)
  return(p)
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
