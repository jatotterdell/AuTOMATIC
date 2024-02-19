#!/usr/bin/env Rscript

pkgs <- c("dplyr", "forcats", "redcapAPI", "lubridate")
for (i in pkgs) {
  suppressMessages(library(i, character.only = TRUE))
}

# Functions ----

source("R/middleware/functions.R")
source("R/middleware/trial_params.R")

readRenviron(".env")

rcon <- redcapAPI::redcapConnection(
  url = "https://redcap.telethonkids.org.au/redcap/api/",
  token = Sys.getenv("AUTOMATIC_TOKEN")
)
current_data <- redcapAPI::exportRecords(rcon) %>%
  as_tibble() %>%
  mutate(
    date_vaccine_due = as_date(date_vaccine_due),
    expected_date_sms_sent = as_date(expected_date_sms_sent),
    actual_date_sms_sent = as_date(actual_date_sms_sent),
    date_of_vaccination_administration = as_date(date_of_vaccination_administration),
    randomisation_outcome = as.character(randomisation_outcome)
  )
current_sites <- sort(unique(current_data$clinic_id))

# Format the data as per process.R ----

sys_date <- as.Date(max(current_data$redcap_dattim))
todays_date <- Sys.Date()
refdate <- sys_date - 7

dat <- current_data %>%
  dplyr::select(
    -child_date_of_birth,
    -date_vaccine_due_clean, -date_vaccine_due_comment, -expected_date_sms_sent_clean,
    -expected_date_sms_sent_comment, -actual_date_sms_sent_clean, -actual_date_sms_sent_comment,
    -date_of_vaccine_administration_clean, -date_of_vaccine_administration_comment, -product_name_of_vaccine_administered
  ) %>%
  dplyr::filter(!(!is.na(date_vaccine_due) & date_vaccine_due <= as.Date("2021-01-10"))) # Exclude the incorrectly synchronised record which was prior to start-up
ordr_dat <- get_ordered_dat(dat)
proc_dat <- get_processed_data(ordr_dat, refdate)
indx_dat <- get_index_data(proc_dat)
indx_dat <- dedup_index_records(indx_dat, dat)
excl_dat <- indx_dat %>%
  filter(current_eligible_vaccination == 2, adm_m_due < -14) %>%
  select(parent_id, child_id, vaxseq) %>%
  mutate(exclude = 1)
excl_dat <- ordr_dat %>%
  left_join(excl_dat, by = c("parent_id", "child_id", "vaxseq")) %>%
  filter(is.na(exclude))

proc_dat <- get_processed_data(excl_dat, refdate)
indx_dat <- get_index_data(proc_dat)
indx_dat <- dedup_index_records(indx_dat, dat)
indx_dat <- indx_dat |> filter_missing_index_receipts()
pdue_dat <- get_past_due_data(indx_dat)

n_rand <- 2128 + 371 + 693 + 529 + 3 + 483 + 631 + 473 + 473 + 446 + 632 + 406 + 392 + 451 + 522 + 428 + 430 +
  494

cat(
  paste0("Randomised: ", n_rand),
  paste0("Index:    ", nrow(indx_dat)),
  paste0("Past due: ", nrow(pdue_dat)),
  sep = "\n"
)

dat %>%
  group_by(clinic_id) %>%
  summarise(
    randomised = length(unique(parent_id)),
    count = n(),
    most_recent_data = max(redcap_lastmod),
    most_recent_vax_receipt = max(date_of_vaccination_administration, na.rm = TRUE)
  ) %>%
  print()

# Permute the arm
indx_dat %>%
  dplyr::count(randomisation_outcome) %>%
  mutate(randomisation_outcome = c("1", sample(as.character(2:13), 12))) %>%
  arrange(as.integer(randomisation_outcome))
dat %>%
  dplyr::filter(opted_out == 1) %>%
  dplyr::select(parent_id) %>%
  dplyr::distinct()
