# Setup ----
library(dplyr)
library(lubridate)
library(forcats)
library(qs)

readRenviron(".env")


# Functions ----
source(file.path("R", "middleware", "trial_params.R"))
source(file.path("R", "middleware", "functions.R"))

process_data <- function(dat_raw, refdate = as.Date("2024-03-25")) {
  pastduedate <- refdate - 28
  dat_ordered <- get_ordered_dat(dat_raw)
  dat_processed <- get_processed_data(dat_ordered, ref_date = refdate)
  dat_index <- get_index_data(dat_processed)
  dat_index <- dedup_index_records(dat_index, dat_raw)

  # Exclude participants who receive index vax more
  # than 14 days prior to due date (should only ever occur for 2 month vaccine).
  dat_excl <- dat_index |>
    filter(current_eligible_vaccination == 2, adm_m_due < -14) |>
    select(parent_id, child_id, vaxseq) |>
    mutate(exclude = 1)

  # Second pass to apply exclusion of 2 month vax administered < -14 days
  dat_ordered_excl <- dat_ordered %>%
    left_join(dat_excl, by = c("parent_id", "child_id", "vaxseq")) %>%
    filter(is.na(exclude))
  dat_processed_excl <- get_processed_data(dat_ordered_excl, refdate)
  dat_index <- get_index_data(dat_processed_excl)

  # De-duplicate the index records
  dat_index <- dedup_index_records(dat_index, dat_raw)

  # Apply filter to sites where Medical Directory
  # issue was present June 2022 to November 2022
  dat_index <- filter_missing_index_receipts(dat_index)

  # Identify records which are past the due date
  dat_pastdue <- get_past_due_data(dat_index)
  return(dat_pastdue)
}


# Data ----
final_date <- as.Date("2024-05-07")
ref_date <- as.Date("2024-03-25")
dat_raw <- qs::qread(
  file.path(Sys.getenv("AUTOMATIC_RDS"), "data-redcap.qs")
) |>
  filter(is.na(date_vaccine_due) | date_vaccine_due <= ref_date)
dat_pastdue <- process_data(dat_raw, ref_date)

qs::qsave(dat_pastdue, file = file.path(Sys.getenv("AUTOMATIC_RDS"), "data-middleware.qs"))
