library(DBI)
library(RPostgres)
library(dplyr)
library(lubridate)
library(qs)

# This assumes that the automatic middleware database dump has been restored locally
# Requires .env variables USER and PASSWORD
readRenviron(".env")
usr <- Sys.getenv("USER")
pwd <- Sys.getenv("PASSWORD")

get_rand <- function(db) {
  rand_list_entry <- dbGetQuery(
    db,
    "select * from automatic_randomisationlistentry"
  ) |>
    as_tibble()

  rand_record <- dbGetQuery(
    db,
    "select * from automatic_randomisationrecord"
  ) |>
    as_tibble()

  # Note for second parent's of an existing child
  # no randomisation is generated, instead it points
  # to the other parents allocation (randomisation_source == "C")
  rand <- left_join(
    rand_record,
    rand_list_entry,
    join_by(randomisationlist_entry_id == id)
  ) |>
    rename(rand_date = created_at) |>
    mutate(rand_date = as_date(rand_date)) |>
    select(-request_ipaddr)
  return(rand)
}

get_randomisation_dates <- function(db) {
  rand_list_entry <- dbGetQuery(
    db,
    "select * from automatic_randomisationlistentry"
  ) |>
    as_tibble()

  rand_record <- dbGetQuery(
    db,
    "select * from automatic_randomisationrecord"
  ) |>
    as_tibble()

  # Note for second parent's of an existing child
  # no randomisation is generated, instead it points
  # to the other parents allocation (randomisation_source == "C")
  rand <- left_join(
    rand_record,
    rand_list_entry,
    join_by(randomisationlist_entry_id == id)
  ) |>
    rename(rand_date = created_at) |>
    mutate(rand_date = as_date(rand_date))

  # New randomisations
  rand_new_record <- rand |>
    filter(!is.na(randomisation_outcome)) |>
    select(parent_id, rand_date, randomisation_outcome, randomisation_source)

  # Existing randomisations (co-parent)
  rand_existing_record <- rand |>
    filter(randomisation_source == "C", is.na(randomisation_outcome)) |>
    select(parent_id, rand_date, randomisation_source, randomisationrecord_entry_id) |>
    distinct()

  rand_existing_record <- rand_existing_record |>
    left_join(
      select(rand, id, randomisation_outcome, parent_id) |>
        rename(coparent_id = parent_id),
      join_by(randomisationrecord_entry_id == id)
    ) |>
    select(-randomisationrecord_entry_id)

  rand_records <- bind_rows(
    rand_new_record,
    rand_existing_record
  )

  # There is one record where we have a sequence:
  # - parent_id: 4A1710F9D65BD57BDED8B9FF15C6BC3A925A4EC50FD4FBA7F3D98D9F3357A1C0
  # - recordentry: 14451
  # - recordentry: 7908
  # - randomisation_outcome: 6
  # I fix this manually here
  # I don't really care about the outcomes though, just the randomisation dates
  rand_records <- rand_records |>
    mutate(
      randomisation_outcome = if_else(
        parent_id == "4A1710F9D65BD57BDED8B9FF15C6BC3A925A4EC50FD4FBA7F3D98D9F3357A1C0",
        6,
        randomisation_outcome
      )
    ) |>
    arrange(rand_date)
  return(rand_records)
}

get_randomisation_list_dates <- function(db) {
  rand_list <- dbGetQuery(
    db,
    "select * from automatic_randomisationlist"
  ) |>
    as_tibble() |>
    # Filter out erroneous randomisation list
    filter(id != 19) |>
    mutate(id = 1:n()) |>
    rename(rand_list_id = id, rand_list_start = created_at) |>
    select(-is_active) |>
    mutate(rand_list_start = date(rand_list_start))
  return(rand_list)
}

# Need to run:
#   sudo service postgresql start
db <- dbConnect(
  RPostgres::Postgres(),
  dbname = "automatic",
  user = usr,
  password = pwd
)
# dbListTables(db)
rand_all <- get_rand(db)
rand_records <- get_randomisation_dates(db)
rand_lists <- get_randomisation_list_dates(db)

dbDisconnect(db)
qs::qsave(rand_all, file.path(Sys.getenv("AUTOMATIC_RDS"), "rand-all.qs"))
qs::qsave(rand_records, file.path(Sys.getenv("AUTOMATIC_RDS"), "rand-dates.qs"))
qs::qsave(rand_lists, file.path(Sys.getenv("AUTOMATIC_RDS"), "rand-list-dates.qs"))
