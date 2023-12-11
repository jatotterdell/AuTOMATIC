# Setup ----
library(dplyr)
library(lubridate)
library(qs)
readRenviron(".env")

raw_data <- qs::qread(
  file.path(Sys.getenv("AUTOMATIC_RDS"), "redcap-data.qs")
)


# Transform data ----
dat <- raw_data |>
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
      # Sometimes actual lines up with expected row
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
  )
