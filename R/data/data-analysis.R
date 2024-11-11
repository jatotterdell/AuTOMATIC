# Purpose ----
#
# The purpose of this script is to take the transformed data from data-transform.R
# and from this transformed data derive the data set(s) to be used in analyses.
# In particular, this script aims to flag:
#   - index vaccinations
#   - vaccinations which were due prior to dropping of the control arm


# Setup ----
library(dplyr)
library(lubridate)
library(forcats)
library(qs)

readRenviron(".env")

drop_ctrl_date <- date("2021-12-17")
drop_ctrl_due_date <- drop_ctrl_date + days(28)

dat_rand_lists <- dplyr::tibble(
  rand_list_id = 1:17,
  rand_list_start = as.Date(c(
    "2021-01-01",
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

# Data ----
dat_trans <- qread(file.path(Sys.getenv("AUTOMATIC_RDS"), "data-transformed.qs"))
dat_rand <- qread(file.path(Sys.getenv("AUTOMATIC_RDS"), "rand-all.qs"))
dat_rand_dates <- qread(file.path(Sys.getenv("AUTOMATIC_RDS"), "rand-dates.qs")) |>
  select(-randomisation_outcome)
# dat_rand_lists <- qread(file.path(Sys.getenv("AUTOMATIC_RDS"), "rand-list-dates.qs"))

# Analysis dataset ---
dat_analysis <- dat_trans |>
  select(
    parent_id, child_id, clinic_id, rand, ctrl,
    age, date_vax_due, date_vax_rec, vax_name_rec, date_sms_due, date_sms_rec,
    tt_vax, tt_vax_cens, tt_vax_cens_ext, tt_sms, tt_sms_vax, tt_sms_snd_vax, vax_rec, vax_rec_ot
  ) |>
  filter(!is.na(age)) |>
  mutate(sms_eligible = is.na(tt_vax_cens) | tt_vax_cens >= -14)

# Add randomisation dates
# and randomisation cohorts
dat_analysis <- left_join(
  dat_analysis,
  dat_rand_dates,
  join_by(parent_id)
) |>
  left_join(
    dat_rand_lists,
    join_by(closest(rand_date >= rand_list_start))
  )

# First vaccinations ----
# Just flag the first vaccination occasion post-randomisation
# with no other requirements
dat_analysis <- dat_analysis |>
  mutate(vax_first_child = date_vax_due == min(date_vax_due), .by = c(child_id)) |>
  mutate(vax_first_parent = date_vax_due == min(date_vax_due), .by = c(parent_id)) |>
  mutate(vax_first = vax_first_parent & vax_first_child) |>
  mutate(vax_first_rand = date_vax_due == min(date_vax_due), .by = c(rand_id))


# Index vaccinations ----
# There are a few options here.
# In the middleware, index vaccinations excluded 2-month
# vaccinations which were given more than 14 days before
# the due date, as these cases could not receive any of the messages.
# This could have also been applied to all ages, but this event
# was less common in older age groups and the scripts only processed
# the index vaccination, not all occasions.
# In hindsight, this introduces some selection issues, for example,
# those who received a 2m vaccination are more likely to receive future vaccinations
# so, by selecting an index vaccination based on receipt of on "early" 2m vaccination,
# the probability of on time vaccination is increased.
# The age distribution also changes over time, so probability of vaccination also changes over time.
# The target allocations also change over time, so participants recruited later,
#   may be more/less likely to get vaccinated on time.
# So, the "index" vaccination could be taken as
#  - the first vaccination, with no conditions
#     (the most neutral option, even though not everyone is then "eligible"
#      for the intervention as they get vaccinated before the SMS could possibly be sent.)
#  - the first vaccination which did not occur more than 14 days before the due date
#     (everyone now "eligible" for the intervention)
#  - the first vaccination, unless it was 2m and administered more than 14 days before the due date,
#    in which case the index is the 4m vaccination (middleware)
dat_analysis <- left_join(
  dat_analysis,
  dat_analysis |>
    filter(!((!is.na(tt_vax_cens) & tt_vax_cens < -14))) |>
    mutate(vax_index_child = date_vax_due == min(date_vax_due), .by = c(child_id)) |>
    mutate(vax_index_parent = date_vax_due == min(date_vax_due), .by = c(parent_id)) |>
    mutate(vax_index_rand = date_vax_due == min(date_vax_due), .by = c(rand_id)) |>
    mutate(vax_index = vax_index_parent & vax_index_child) |>
    select(parent_id, child_id, age, starts_with("vax_index")),
  by = c("parent_id", "child_id", "age")
) |>
  mutate(vax_index = if_else(is.na(vax_index), FALSE, vax_index))


# Contemperaneous to control ---
# The control arm was dropped on 2021-12-17
# Therefore, any new parent whose child's vaccination was due
# more than 28 days beyond this date could not have been allocated
# to the control arm. Note that those parents already allocated to
# control arm continue to receive no SMS for subsequent vaccination occasions.
# I want to identify all *parents* whose *index* vaccination (or alternatively *first* vaccination)
# was contemperaneous to control availability
dat_analysis <- dat_analysis |>
  mutate(
    cc_parent = if_else(rand_date <= drop_ctrl_date, 1, 0),
    cc_vax = if_else(date_vax_due <= drop_ctrl_due_date, 1, 0)
  ) |>
  mutate(
    cc_parent_index = any(date_vax_due[vax_index] <= drop_ctrl_due_date),
    cc_parent_first = any(date_vax_due[vax_first] <= drop_ctrl_due_date),
    .by = parent_id
  )

# Save ----
qsave(dat_analysis, file.path(Sys.getenv("AUTOMATIC_RDS"), "data-analysis.qs"))
