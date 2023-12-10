# Setup ----
library(redcapAPI)
library(dplyr)
library(readr)
library(lubridate)
library(qs)

readRenviron(".env")


# REDCAP connection ----
rcon <- redcapAPI::redcapConnection(
  url = "https://redcap.telethonkids.org.au/redcap/api/",
  token = Sys.getenv("AUTOMATIC_TOKEN")
)


# Raw data ----
raw_data <- redcapAPI::exportRecordsTyped(rcon) |>
  as_tibble()


# Save raw data to RDS ----
write_csv(
  raw_data,
  file.path(Sys.getenv("AUTOMATIC_RDS"), "redcap-data.csv")
)
qs::qsave(
  raw_data,
  file.path(Sys.getenv("AUTOMATIC_RDS"), "redcap-data.qs")
)
