#!/usr/bin/env Rscript

pkgs <- c("dplyr", "tidyr", "forcats", "redcapAPI", "lubridate", "ggplot2", "fable")
for (i in pkgs) {
  suppressMessages(library(i, character.only = TRUE))
}

# Functions ----

source("R/functions.R")
readRenviron(".env")

rcon <- redcapAPI::redcapConnection(
  url = "https://redcap.telethonkids.org.au/redcap/api/",
  token = Sys.getenv("AUTOMATIC_TOKEN")
)
current_data <- redcapAPI::exportRecordsTyped(rcon) %>%
  as_tibble() %>%
  mutate(
    date_vaccine_due = as_date(date_vaccine_due),
    expected_date_sms_sent = as_date(expected_date_sms_sent),
    actual_date_sms_sent = as_date(actual_date_sms_sent),
    date_of_vaccination_administration = as_date(date_of_vaccination_administration),
    randomisation_outcome = as.character(randomisation_outcome)
  )
current_sites <- sort(unique(current_data$clinic_id))

dat <- current_data |>
  select(!ends_with(c("_clean", "_comment"))) |>
  select(!child_date_of_birth) |>
  mutate(
    current_eligible_vaccination = factor(
      current_eligible_vaccination,
      levels = c("2", "4", "6", "12", "18", "48")
    )
  ) |>
arrange(parent_id, child_id, current_eligible_vaccination)

# EMT 2022-05-27
ll <- dat |>
  filter(clinic_id == "EMT") |>
  filter(any(between(expected_date_sms_sent, date("2022-05-25"), date("2022-05-29"))), .by = child_id) |>
  arrange(child_id, current_eligible_vaccination) |>
  group_by(child_id) |>
  group_split()
ll[[3]]$child_id
ll[[5]]$child_id
ll[[6]]$child_id
ll[[7]]$child_id

# SAL 2022-07-09 to 2022-07-11
ll <- dat |>
  filter(clinic_id == "SAL") |>
  filter(any(between(expected_date_sms_sent, date("2022-07-05"), date("2022-07-13"))), .by = child_id) |>
  arrange(child_id, current_eligible_vaccination) |>
  group_by(child_id) |>
  group_split()

# EMT 2022-08-01
ll <- dat |>
  filter(clinic_id == "EMT") |>
  filter(any(between(expected_date_sms_sent, date("2022-07-31"), date("2022-08-01"))), .by = child_id) |>
  arrange(child_id, current_eligible_vaccination) |>
  group_by(child_id) |>
  group_split()
ll[[1]]$child_id
ll[[2]]$child_id

# EDP 2022-09-08
ll <- dat |>
  filter(clinic_id == "EDP") |>
  filter(any(between(expected_date_sms_sent, date("2022-09-06"), date("2022-09-08"))), .by = child_id) |>
  arrange(child_id, current_eligible_vaccination) |>
  group_by(child_id) |>
  group_split()
ll[[1]]$child_id

# SAL 2022-12-19 -- 2022-12-23
ll <- dat |>
  filter(clinic_id == "SAL") |>
  filter(any(between(expected_date_sms_sent, date("2022-12-16"), date("2022-12-24"))), .by = child_id) |>
  arrange(child_id, current_eligible_vaccination) |>
  group_by(child_id) |>
  group_split()
ll[[1]]$child_id
ll[[3]]$child_id

# GVR and TVB 2023-02-23 -- 2023-02-24
ll <- dat |>
  filter(clinic_id %in% c("GVR", "TVB")) |>
  filter(any(between(expected_date_sms_sent, date("2023-02-20"), date("2023-02-25"))), .by = child_id) |>
  arrange(child_id, current_eligible_vaccination) |>
  group_by(child_id) |>
  group_split()

# SAL 2023-02-28 -- 2023-03-08
ll <- dat |>
  filter(clinic_id == "SAL") |>
  filter(any(between(expected_date_sms_sent, date("2023-02-25"), date("2023-03-09"))), .by = child_id) |>
  arrange(child_id, current_eligible_vaccination) |>
  group_by(child_id) |>
  group_split()


# SAL 2023-06-15 -- 2023-06-23
ll <- dat |>
  filter(clinic_id == "SAL") |>
  filter(any(between(expected_date_sms_sent, date("2023-06-14"), date("2023-06-24"))), .by = child_id) |>
  arrange(child_id, current_eligible_vaccination) |>
  group_by(child_id) |>
  group_split()
ll[[1]]$child_id
ll[[2]]$child_id
ll[[5]]$child_id
ll[[6]]$child_id
ll[[7]]$child_id
ll[[8]]$child_id
ll[[9]]$child_id

# SAL 2023-07-06 -- 2023-07-15
ll <- dat |>
  filter(clinic_id == "SAL") |>
  filter(any(between(expected_date_sms_sent, date("2023-07-04"), date("2023-07-09"))), .by = child_id) |>
  arrange(child_id, current_eligible_vaccination) |>
  group_by(child_id) |>
  group_split()
ll[[1]]$child_id
ll[[2]]$child_id
ll[[3]]$child_id
ll[[4]]$child_id
ll[[5]]$child_id
ll[[6]]$child_id

# GVL 2023-07-15
ll <- dat |>
  filter(clinic_id == "GVL") |>
  filter(any(between(expected_date_sms_sent, date("2023-07-12"), date("2023-07-17"))), .by = child_id) |>
  arrange(child_id, current_eligible_vaccination) |>
  group_by(child_id) |>
  group_split()
ll[[1]]$child_id
ll[[2]]$child_id
ll[[4]]$child_id

# PDS 2023-07-23 -- 2023-07-25
ll <- dat |>
  filter(clinic_id == "PDS") |>
  filter(any(between(expected_date_sms_sent, date("2023-07-20"), date("2023-07-25"))), .by = child_id) |>
  arrange(child_id, current_eligible_vaccination) |>
  group_by(child_id) |>
  group_split()
ll[[1]]$child_id
ll[[2]]$child_id
ll[[3]]$child_id
ll[[4]]$child_id
ll[[5]]$child_id
ll[[6]]$child_id
ll[[7]]$child_id
ll[[8]]$child_id

# SAL 2023-07-29 -- 2023-08-10
ll <- dat |>
  filter(clinic_id == "SAL") |>
  filter(any(between(expected_date_sms_sent, date("2023-07-26"), date("2023-08-11"))), .by = child_id) |>
  arrange(child_id, current_eligible_vaccination) |>
  group_by(child_id) |>
  group_split()
ll[[1]]$child_id
ll[[2]]$child_id
ll[[4]]$child_id
ll[[7]]$child_id
ll[[8]]$child_id
ll[[9]]$child_id
ll[[10]]$child_id
ll[[11]]$child_id
ll[[12]]$child_id
ll[[13]]$child_id

# Check GUI > 2023-02-01
ll <- dat |>
  filter(clinic_id == "GUI") |>
  filter(any(expected_date_sms_sent >= date("2023-02-01")), .by = child_id) |>
  arrange(child_id, current_eligible_vaccination) |>
  group_by(child_id) |>
  group_split()
