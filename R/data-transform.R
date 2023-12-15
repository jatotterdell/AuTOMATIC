# Setup ----
library(dplyr)
library(lubridate)
library(qs)
readRenviron(".env")


# Raw data ----
raw_data <- qs::qread(
  file.path(Sys.getenv("AUTOMATIC_RDS"), "redcap-data.qs")
)


# Transform data ----
dat <- raw_data |>
  # Filter out the datavation test clinic which accidentally synced.
  filter(clinic_id != "DVN") |>
  select(!ends_with(c("_clean", "_comment"))) |>
  select(!child_date_of_birth) |>
  mutate(current_eligible_vaccination = as.numeric(current_eligible_vaccination)) |>
  arrange(parent_id, child_id, clinic_id, current_eligible_vaccination) |>
  rename(rand = randomisation_outcome, age = current_eligible_vaccination) |>
  # Need to realign SMS and vaccine receipt dates
  mutate(
    date_vax_due = date_vaccine_due,
    date_vax_rec = case_when(
      # If there's no change, it must be missing
      date_of_vaccination_administration == lead(date_of_vaccination_administration) ~ NA_Date_,
      # Otherwise should be in subsequent row
      TRUE ~ lead(date_of_vaccination_administration),
    ),
    date_sms_due = expected_date_sms_sent,
    date_sms_rec = case_when(
      # Sometimes actual row lines up with expected row
      abs(expected_date_sms_sent - actual_date_sms_sent) <= 1 ~ actual_date_sms_sent,
      # If there's no change, it must be missing
      lead(actual_date_sms_sent) <= actual_date_sms_sent ~ NA_Date_,
      # Per the intervention, 7-days is the maximum lag,
      # just allow 14 in case anything unexpected going on
      lead(actual_date_sms_sent) - expected_date_sms_sent > 14 ~ NA_Date_,
      # Most often it's just in the subsequent row
      TRUE ~ lead(actual_date_sms_sent)
    ),
    .by = c(parent_id, child_id, clinic_id)
  ) |>
  mutate(
    tt_vax = interval(date_vax_due, date_vax_rec) %/% days(1),
    tt_sms = interval(date_sms_due, date_sms_rec) %/% days(1)
  ) |>
  mutate(
    # Positive censoring, time-to-vax limited by the system
    tt_cens = case_when(
      age %in% c(2, 4) ~ pmax(28, interval(date_vax_due, date_vax_due + months(1) - days(1)) %/% days(1)),
      age %in% c(6, 12) ~ interval(date_vax_due, date_vax_due + months(5) - days(1)) %/% days(1),
      age == 18 ~ interval(date_vax_due, date_vax_due + months(29) - days(1)) %/% days(1),
      age == 48 ~ interval(date_vax_due, date_vax_due + years(1) - days(1)) %/% days(1)
    ),
    # Negative censoring, unlikely to receive more than 1 month before it's due...
    # Usually due to a previous vax, e.g. 48-month receipt date is actually for 18-month vaccine
    tt_cens_neg = interval(date_vax_due, date_vax_due - months(1)) %/% days(1),
    # Apply censoring to time-to-vax
    tt_vax_cens = if_else(between(tt_vax, tt_cens_neg, tt_cens), tt_vax, NA_real_),
    # Any vax received?
    vax_rec = if_else(!is.na(tt_vax_cens), 1, 0),
    # Vax received on time?
    vax_rec_ot = case_when(
      is.na(tt_vax_cens) ~ 0,
      between(tt_vax_cens, -28, 28) ~ 1,
      TRUE ~ 0
    )
  )


dat_sub <- dat |>
  filter(!is.na(age))

# Identify "first" encounter for each parent
dat_first <- dat_sub |>
  # Want first due vaccine
  arrange(parent_id, date_vaccine_due) |>
  mutate(
    vax_first = if_else(row_number() == 1, 1, 0),
    .by = parent_id
  )
dat_first_sub <- dat_first |>
  filter(vax_first == 1)


# Identify "index" for each parent, which may not be the same thing as first
dat_index <- dat_first |>
  # If received vax before eligible for intervention, don't use as the index
  # as have not actually received an intervention yet.
  filter(is.na(tt_vax) | tt_vax >= -14) |>
  mutate(
    vax_index = if_else(row_number() == 1, 1, 0),
    .by = parent_id
  )
dat_index_sub <- dat_index |>
  filter(vax_index == 1)

# Need to exclude duplicate children (same child, different parent)
dat_index_sub_1 <- dat_index_sub |>
  filter(n() == 1, .by = child_id)
dat_index_sub_2 <- dat_index_sub |>
  filter(n() > 1, .by = child_id) |>
  arrange(child_id, date_vaccine_due) |>
  arrange(child_id, date_vax_rec) |>
  filter(row_number() == 1, .by = child_id)
dat_index_sub <- bind_rows(dat_index_sub_1, dat_index_sub_2) |>
  select(
    parent_id,
    child_id,
    clinic_id,
    rand,
    age,
    date_vax_due,
    date_vax_rec,
    date_sms_due,
    date_sms_rec,
    tt_vax,
    tt_vax_cens,
    vax_rec,
    vax_rec_ot
  )
