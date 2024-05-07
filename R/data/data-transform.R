# Setup ----
library(dplyr)
library(lubridate)
library(forcats)
library(qs)

readRenviron(".env")


# Functions ----
source(file.path("R", "middleware", "trial_params.R"))
source(file.path("R", "middleware", "functions.R"))

next_due_date <- function(x, age) {
  d <- day(x)
  m <- floor_date(x, "month")
  m_add <- ifelse(
    age %in% c(2, 4), 2,
    ifelse(age %in% c(6, 12), 6,
      ifelse(age == 18, 36, NA_real_)
    )
  )
  nxt <- m + months(m_add)
  d_nxt <- days_in_month(nxt)
  day(nxt) <- d_nxt
  nxt <- nxt + days(pmax(0, d - d_nxt))
  return(nxt)
}
# next_due_date(c(date("2022-12-31"), date("2022-07-31")), c(2, 2))


# Raw data ----
raw_data <- qs::qread(
  file.path(Sys.getenv("AUTOMATIC_RDS"), "data-redcap.qs")
)


# Manual fixes for duplicate child records ----
# Some children have record at two sites (mostly PDS and SHP)
# There's only 27 of them
# I have manually assessed these and chosen to keep one of them on the following basis:
# - if they have a vaccination administration record associated with the due date, keep that clinic
# - otherwise, keep clinic with most recent vaccination
# - otherwise, arbitrarily just chose one clinic to keep
raw_data |>
  count(child_id, current_eligible_vaccination) |>
  filter(n > 1)
# raw_data |>
#   filter(child_id == "F2E18DDA25603B3F5774D84021D9D91B426ACAE0E7B02BDC06DD98EC91B6328C") |>
#   arrange(clinic_id, date_vaccine_due) |>
#   print(width = Inf)
raw_data <- raw_data |>
  filter(
    !(child_id == "0D87620BA41009A5E71E739E61629A7E9B1362B064E576841DCE734A9E38B022" & clinic_id == "PDS"),
    !(child_id == "1915016EA5FD5910DC764F64E7BADD8FBFF3EE75ED7DC11F0C5C0B222B59F264" & clinic_id == "SHP"),
    !(child_id == "1C3B7238D19B1BB03051BA2CBFF961C9FC2E04215C55E45E4108C6C15CDA5602" & clinic_id == "SHP"),
    !(child_id == "261C3738B55D2CDF8A94573B9D04DAC2AA58ABFB2B4E95390CF55A337BC9F5AF" & clinic_id == "PDS"),
    !(child_id == "27E2B6E52885495E9CF2CE7D25BB9430DEEF006CD03244653099C7EE5D0219A1" & clinic_id == "SHP"),
    !(child_id == "29ADD61650890E19641D1393B35EE6E9E2AC0DFDEEC761F8F9A9BD49421DAEEA" & clinic_id == "SHP"),
    !(child_id == "2CFD9CB12F55A8ACDE4CA1F9D8D2939AE6F939B3E72C6304EF2F933EE2B37274" & clinic_id == "SHP"),
    !(child_id == "370EDC975643FA87DF526BCAB10082A071C191EFD8F8F3FCB38ACC1A98E2C709" & clinic_id == "SHP"),
    !(child_id == "375E731A25439DD4F887FB29EBFA24470DC6B60133F852FA54E2FE258BAE5721" & clinic_id == "MML"),
    !(child_id == "414C35276914437369C84B94BF042A55D7DD7C46B7512646800FFABE43D5FA3C" & clinic_id == "PDS"),
    !(child_id == "4711075FB2EDF21D86E9306D4B1C98222F2830CBBBA5F41069B93E3F3D11DCC4" & clinic_id == "PDS"),
    !(child_id == "4F024090318FEC3A0568E1B7F64B82F45BDA4FF8A644DA226D19EAA3A0CDCEF4" & clinic_id == "PDS"),
    !(child_id == "5CA24854AEBAD354FF21505564EA01F3E5C8810985DCFF9F950D6D184CB734A5" & clinic_id == "PDS"),
    !(child_id == "606C0615336FC171C9A86746AA47C1A662FA87383F7162D18C19483D11709542" & clinic_id == "SHP"),
    !(
      child_id == "6272F1566748D0C45E1CC0E564E6F755602CE2E9DC4EE2BD4634EA3EB23428A6" &
        parent_id == "EDF6BABE60936B9F8F2A92F51282C968A757F4570C57389F3B2EB3125A3C8518" &
        is.na(current_eligible_vaccination)
    ),
    !(child_id == "706A3E71B0146B51F800C4A8A6D7FE79DE3436CD25A5156C63F981DDF9987FB1" & clinic_id == "PDS"),
    !(child_id == "7ACB95BF9850B4C68474F2702FF8DB50BDA93C2984D67322D1E1201071F03D88" & clinic_id == "PDS"),
    !(child_id == "8BE5246F143E8B53EB866963494C2F383E51762B2F68CEE7AC58A211812844C8" & clinic_id == "SHP"),
    !(child_id == "A20264FA3807EA40BDB7939C272E779EDB9644D979DB638C5D9E6F25428C24F1" & clinic_id == "PDS"),
    !(child_id == "AE7FA6CA6D2444048B0DF1EF7DFCD59D66459A735110E4964475F4A6CD11C66C" & clinic_id == "SHP"),
    !(child_id == "BF5461CC2762AACDB1C0C8135A7FFBF4DAEE13ACE21E260FF0E5A74C7863D09B" & clinic_id == "SHP"),
    !(child_id == "DF7C97D6DA89752B8AF6368B41CC99938E3B89310F728C494B5650E25EBDC461" & clinic_id == "PDS"),
    !(child_id == "E763E694AF5D606EDBF93FAC5ED54CDFEDCF8C5C2BA2D675EB6A9AA87ABCD5D8" & clinic_id == "SHP"),
    !(child_id == "EC9350501310FB1B3843ACA1BBAE6B23BB8C8FFEF1C2B73C3EDE7B25C880748C" & clinic_id == "SHP"),
    !(child_id == "F2E18DDA25603B3F5774D84021D9D91B426ACAE0E7B02BDC06DD98EC91B6328C" & clinic_id == "SHP"),
    !(child_id == "69DE6A27C7411D884002A0277196B4B22491800E81FD38570EE0CB5DB1F1620C" & clinic_id == "PDS"),
    !(
      child_id == "45921E33AD72081F69D2A76CE02542FE22FEB8582DEBF062A402332C74D9631E" &
        parent_id == "B6C3178E7934D190FBBF2DAA1171599886E9AACA72057557382EC9F7A7E6D3C8" &
        is.na(current_eligible_vaccination)
    )
  )


# Middleware index data set ----
idx_dat <- get_index_data(get_processed_data(get_ordered_dat(raw_data), today()))


# Transform data ----
dat <- raw_data |>
  # Filter out the datavation test clinic which accidentally synced.
  filter(clinic_id != "DVN") |>
  # Filter out any parents who opted out of SMS
  filter(!any(opted_out == 1, na.rm = TRUE), .by = parent_id) |>
  select(!ends_with(c("_clean", "_comment"))) |>
  select(!child_date_of_birth) |>
  mutate(current_eligible_vaccination = as.numeric(current_eligible_vaccination)) |>
  arrange(child_id, current_eligible_vaccination) |>
  rename(rand = randomisation_outcome, age = current_eligible_vaccination) |>
  # Need to realign SMS and vaccine receipt dates
  mutate(
    ctrl = as.numeric(rand == 1),
    date_vax_due = date(date_vaccine_due),
    date_vax_rec = date(case_when(
      # If there's no change, it must be missing
      date_of_vaccination_administration == lead(date_of_vaccination_administration) ~ NA_Date_,
      # Otherwise should be in subsequent row
      TRUE ~ lead(date_of_vaccination_administration),
    )),
    date_sms_due = date(expected_date_sms_sent),
    date_sms_rec = date(case_when(
      # Sometimes actual row lines up with expected row
      abs(expected_date_sms_sent - actual_date_sms_sent) <= 1 ~ actual_date_sms_sent,
      # If there's no change, it must be missing
      lead(actual_date_sms_sent) <= actual_date_sms_sent ~ NA_Date_,
      # Per the intervention, 7-days is the maximum lag,
      # just allow 14 in case anything unexpected going on
      lead(actual_date_sms_sent) - expected_date_sms_sent > 14 ~ NA_Date_,
      # Most often it's just in the subsequent row
      TRUE ~ lead(actual_date_sms_sent)
    )),
    .by = c(child_id)
  ) |>
  mutate(
    tt_vax = interval(date_vax_due, date_vax_rec) %/% days(1),
    tt_sms = interval(date_sms_due, date_sms_rec) %/% days(1)
  ) |>
  mutate(
    # Positive censoring, if vax too late, could be for the subsequent vaccine, some conservative limits
    tt_cens_pos = case_when(
      age %in% c(2, 4) ~ 42,
      age %in% c(6, 12) ~ 142,
      age %in% c(18, 48) ~ 365,
    )
  ) |>
  mutate(
    # Negative censoring, unlikely to receive more than 1 month before it's due...
    # Usually due to a previous vax, e.g. 48-month receipt date is actually for 18-month vaccine
    tt_cens_neg = interval(date_vax_due, date_vax_due - months(1)) %/% days(1),
    # Apply censoring to time-to-vax
    tt_vax_cens = if_else(between(tt_vax, tt_cens_neg, tt_cens_pos), tt_vax, NA_real_),
    # Any vax received?
    vax_rec = if_else(!is.na(tt_vax_cens), 1, 0),
    # Vax received on time?
    vax_rec_ot = case_when(
      is.na(tt_vax_cens) ~ 0,
      between(tt_vax_cens, -28, 28) ~ 1,
      TRUE ~ 0
    ),
    vax_rec_ot_alt = case_when(
      is.na(tt_vax) ~ 0,
      tt_vax <= 28 ~ 1,
      TRUE ~ 0
    )
  ) |>
  arrange(child_id, date_vax_due)

qs::qsave(dat, file = file.path(Sys.getenv("AUTOMATIC_RDS"), "data-transformed.qs"))





dat |>
  select(parent_id, child_id, age, date_vax_due, date_vax_rec, tt_vax) |>
  filter(!is.na(age)) |>
  View()

# Analysis dataset ---
dat_analysis <- dat |>
  select(
    parent_id, child_id, clinic_id, rand, ctrl,
    age, date_vax_due, date_vax_rec, date_sms_due, date_sms_rec,
    tt_vax, tt_vax_cens, tt_sms, vax_rec, vax_rec_ot, vax_rec_ot_alt
  ) |>
  filter(!is.na(age))
# Exclude vaccinations which occur after a missed 2-month vaccination as
# no SMS's are sent for those occasions
dat1 <- dat_analysis |>
  filter(!any(age == 2 & lead(age) == 6), .by = child_id)
dat2 <- dat_analysis |>
  filter(any(age == 2 & is.na(lead(age))), .by = child_id)
dat3 <- dat_analysis |>
  filter(any(age == 2 & lead(age) == 6), .by = child_id) |>
  filter(age == 2)
dat_analysis <- bind_rows(dat1, dat2, dat3) |>
  arrange(child_id, parent_id, clinic_id, date_vax_due) |>
  filter(!is.na(age)) |>
  mutate(
    vax_first = if_else(row_number() == 1, 1, 0), .by = child_id
  )


# Index vaccnations ----
# Often, the 2-month vaccination as administered more than 14 days before the due date
# in which case, the participant could not possibly receive any of the interventions
# Therefore, if a 2-month vaccine was given more than 14 days early, we won't count it
# as an index vaccination and that child's 4-month becomes the index vaccination.
dat_excl <- dat_analysis |>
  filter(age == 2 & tt_vax < -14) |>
  select(parent_id, child_id, age) |>
  mutate(indx_excl = 1)
dat_analysis_2 <- left_join(dat_analysis, dat_excl, by = c("parent_id", "child_id", "age")) |>
  filter(is.na(indx_excl))
dat_index <- dat_analysis_2 |>
  arrange(date_vax_due) |>
  filter(row_number() == 1, .by = parent_id) |>
  filter(row_number() == 1, .by = child_id)


# SCRATCH ----

# Children who came in too early to get intervention
dat_analysis |>
  filter(tt_vax_cens < -14) |>
  print(n = Inf)

# Days between due dates
# What is the SmartVax logic here?
# Suspect it always uses the 2-mont has the reference
dat |>
  filter(any(day(date_vaccine_due) == 31), .by = child_id) |>
  select(child_id, age, date_vaccine_due, tt_cens) |>
  mutate(gap = date(date_vaccine_due) - date(lag(date_vaccine_due)), .by = child_id) |>
  filter(!is.na(age)) |>
  print(n = Inf)



dat |>
  filter(any(date(date_vaccine_due) == date("2022-12-30")), .by = child_id) |>
  select(child_id, age, date_vaccine_due) |>
  mutate(gap = date(date_vaccine_due) - date(lag(date_vaccine_due)), .by = child_id) |>
  filter(!is.na(age)) |>
  print(n = Inf)

dat |>
  filter(any(date(date_vaccine_due) == date("2022-08-31")), .by = child_id) |>
  select(child_id, age, date_vaccine_due) |>
  mutate(gap = date(date_vaccine_due) - date(lag(date_vaccine_due)), .by = child_id) |>
  filter(!is.na(age)) |>
  print(n = Inf)

dat_sub <- dat |>
  filter(!is.na(age))

# Identify "first" encounter for each parent
dat_first <- dat_sub |>
  # Want first due vaccine
  arrange(parent_id, date_vaccine_due) |>
  mutate(
    vax_first = if_else(row_number() == 1, 1, 0),
    .by = parent_id
  )
dat_first_sub <- dat_first |>
  filter(vax_first == 1)


# Identify "index" for each parent, which may not be the same thing as first
dat_index <- dat_first |>
  # If received vax before eligible for intervention, don't use as the index
  # as have not actually received an intervention yet.
  filter(is.na(tt_vax) | tt_vax >= -14) |>
  mutate(
    vax_index = if_else(row_number() == 1, 1, 0),
    .by = parent_id
  )
dat_index_sub <- dat_index |>
  filter(vax_index == 1)

# Need to exclude duplicate children (same child, different parent)
dat_index_sub_1 <- dat_index_sub |>
  filter(n() == 1, .by = child_id)
dat_index_sub_2 <- dat_index_sub |>
  filter(n() > 1, .by = child_id) |>
  arrange(child_id, date_vaccine_due) |>
  arrange(child_id, date_vax_rec) |>
  filter(row_number() == 1, .by = child_id)
dat_index_sub <- bind_rows(dat_index_sub_1, dat_index_sub_2) |>
  select(
    parent_id,
    child_id,
    clinic_id,
    rand,
    age,
    date_vax_due,
    date_vax_rec,
    date_sms_due,
    date_sms_rec,
    tt_vax,
    tt_vax_cens,
    vax_rec,
    vax_rec_ot
  )
