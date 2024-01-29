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


# Raw data ----
raw_data <- qs::qread(
  file.path(Sys.getenv("AUTOMATIC_RDS"), "redcap-data.qs")
)

# Check randomisation count ---
pdat <- raw_data |>
  filter(clinic_id != "DVN") |>
  arrange(child_id, parent_id, date_vaccine_due) |>
  filter(row_number() == 1, .by = c(child_id)) |>
  filter(row_number() == 1, .by = parent_id) |>
  count(clinic_id, dte2 = date(redcap_dattim)) |>
  complete(clinic_id, dte2 = seq(min(dte2), max(dte2), by = "day"), fill = list(n = 0)) |>
  mutate(cn = cumsum(n), .by = clinic_id)
pdat |>
  ggplot(aes(dte2, cn)) +
  geom_step() +
  facet_wrap(~clinic_id) +
  scale_x_date("Due date", breaks = "6 months") +
  labs(y = "Number randomised") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
pdat |>
  filter(dte2 >= date("2024-01-01")) |>
  mutate(week = week(dte2)) |>
  summarise(n = sum(n), cn = cumsum(n), .by = c(clinic_id, week)) |>
  ggplot(aes(week, n)) +
  geom_point() +
  facet_wrap(~clinic_id) +
  labs(y = "Number randomised (per week)", x = "Week (starting 2024-01-01)")
