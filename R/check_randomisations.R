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

rdat <- current_data |>
  filter(redcap_dattim == min(redcap_dattim), .by = parent_id) |>
  select(parent_id, redcap_dattim) |>
  arrange(redcap_dattim)

rdat <- rdat |>
  count(rdate = as.Date(redcap_dattim)) |>
  complete(rdate = seq.Date(min(rdate), max(rdate), by = "1 day"), fill = list(n = 0)) |>
  mutate(cn = cumsum(n))

tmp <- as_tsibble(rdat) |>
  model(ETS(cn)) |>
  forecast(h = "200 days") |>
  mutate(flag = .mean >= 10000)
cross <- min(tmp$rdate[tmp$flag])

theme_set(theme_bw(base_size = 14))
tmp |>
  autoplot(rdat) +
  geom_hline(yintercept = 10000) +
  geom_vline(xintercept = cross) +
  geom_vline(xintercept = max(rdat$rdate), linetype = 2) +
  scale_x_date(breaks = "1 months") +
  scale_y_continuous(breaks = seq(0, 10000, 1000)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "REDCap record date", y = "Cumulative number of parents")
