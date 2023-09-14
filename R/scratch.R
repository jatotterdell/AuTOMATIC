library(redcapAPI)
library(dplyr)
library(tidyr)
library(lubridate)
library(forcats)

readRenviron(".env")

rcon <- redcapConnection(
    url = Sys.getenv("AUTOMATIC_URI"),
    token = Sys.getenv("AUTOMATIC_TOKEN")
)

dat <- exportRecords(rcon) |>
    as_tibble()
dat <- dat |>
    select(
        parent_id,
        child_id,
        clinic_id,
        current_eligible_vaccination,
        date_vaccine_due,
        randomisation_outcome,
        expected_date_sms_sent,
        actual_date_sms_sent,
        sms_delivery_failure_indicator,
        date_of_vaccination_administration,
        opted_out,
        redcap_dattim,
        redcap_lastmod
    ) |>
    mutate(
        across(c(
            date_vaccine_due,
            actual_date_sms_sent,
            expected_date_sms_sent,
            date_of_vaccination_administration
        ), as_date)
    )

datp <- dat |>
    group_by(parent_id, child_id) |>
    arrange(current_eligible_vaccination, .by_group = TRUE) |>
    mutate(
        datev = if_else(
            is.na(lead(date_of_vaccination_administration)),
            NA_Date_,
            if_else(lead(date_of_vaccination_administration) != date_of_vaccination_administration |
                is.na(date_of_vaccination_administration), lead(date_of_vaccination_administration), NA_Date_)
        ),
        ttv = interval(date_vaccine_due, datev) %/% days(1),
        ttv = if_else(ttv < -20, NA_real_, ttv)
    ) |>
    ungroup()

datp |>
    filter(clinic_id == "GUI") |>
    View()
datp |> filter(child_id == "865076FE8156D594143BA027BED7D7DCCEC956E952FCA94E019DB751D2829440")
datp |> filter(child_id == "74B4A2E2BC4345C0C0F945042A42BC3D226D9E073DBD14122765BA1252435DDB")

datp |>
    filter(clinic_id == "TRT", current_eligible_vaccination == "12") |>
    select(child_id, current_eligible_vaccination, date_vaccine_due, datev, ttv, actual_date_sms_sent) |>
    print(n = Inf)
datp |>
    filter(clinic_id == "TRT") |>
    select(child_id, randomisation_outcome, current_eligible_vaccination, date_vaccine_due, datev, ttv, date_of_vaccination_administration, actual_date_sms_sent) |>
    group_by(child_id) |>
    filter(any(current_eligible_vaccination == "4"))

datp |>
    filter(clinic_id == "255") |>
    group_by(child_id) |>
    filter(any(current_eligible_vaccination == "2")) |>
    ungroup()
datp |> filter(parent_id == "350854FD67D631037E25B8CC961A071B7289A9FEF2193504BEF843CB85D24AE9")


datp |>
    filter(!is.na(current_eligible_vaccination), date_vaccine_due < as.Date("2023-01-01")) |>
    group_by(clinic_id, current_eligible_vaccination) |>
    summarise(n = sprintf("%i (%.2f)", sum(is.na(ttv)), mean(is.na(ttv)))) |>
    spread(current_eligible_vaccination, n)

datp |>
    filter(clinic_id == "PDS") |>
    group_by(child_id) |>
    filter(
        any(current_eligible_vaccination == "4"),
        !is.na(current_eligible_vaccination)
    ) |>
    filter(is.na(ttv[current_eligible_vaccination == "4"])) |>
    print(n = Inf)



datp |>
    filter(date_vaccine_due <= as.Date("2021-12-31")) |>
    filter(!is.na(current_eligible_vaccination)) |>
    group_by(clinic_id, current_eligible_vaccination) |>
    summarise(na = sprintf("%i (%.2f)", sum(is.na(ttv)), mean(is.na(ttv)))) |>
    spread(current_eligible_vaccination, na)
