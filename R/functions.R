#------------------------
# functions.R
#------------------------


get_ordered_dat <- function(dat) {
  # Order the records to align the administration dates
  # Order is:
  #   - records with !NA date_of_vaccination_administration
  #   - date_of_vaccination_administration
  #   - date of record creation (redcap_dattim)
  #   - date of last modification (redcap_lastmod)
  # Need to identify the index child as first child encountered in the system
  # All other children will be excluded from the automated analyses
  dat_ordered <- dat %>%
    group_by(parent_id) %>%
    mutate(any_optout = ifelse(any(opted_out == 1, na.rm = T), 1, 0)) %>%
    group_by(parent_id, child_id) %>%
    mutate(n = max(row_number()), first_encounter = min(redcap_dattim)) %>%
    group_by(parent_id) %>%
    arrange(redcap_dattim, date_vaccine_due) %>%
    mutate(index_child_id = child_id[1], index_child = child_id == index_child_id) %>%
    group_by(parent_id, child_id) %>%
    arrange(
      parent_id,
      child_id,
      !is.na(date_of_vaccination_administration),
      date_of_vaccination_administration,
      redcap_dattim,
      redcap_lastmod
    ) %>%
    mutate(vaxseq = cumsum(!is.na(current_eligible_vaccination))) %>%
    filter(vaxseq > 0)
  return(dat_ordered)
}


#' Process raw data
#'
#' Needs to check raw data for any coding issues etc.
#'
#' @param dat_ordered The raw data.
#' @param ref_date The reference date from which to calculate how much time has passed since the vaccine due date.
#'   This should probably be the date on which the function was called, i.e. \code{Sys.Date()}.
#'
#' @return A \code{tibble}.
get_processed_data <- function(dat_ordered, ref_date) {
  if (!lubridate::is.Date(ref_date)) {
    stop("ref_date is not a date.")
  }
  if (nrow(dat_ordered) == 0) {
    stop("dat_ordered has zero rows.")
  }

  # Identify record where new date of administration is observed
  # If only 1 record or all date_vax_adm NA then return NA
  # If more than one record identify
  # first change from NA to non-NA OR first change in value of date_of_vaccination_administration
  first_change_adm_date <- dat_ordered %>%
    group_by(parent_id, child_id) %>%
    summarise(
      chg_adm = ifelse(
        all(is.na(date_of_vaccination_administration)) | n() == 1,
        NA,
        which(
          (date_of_vaccination_administration != lag(date_of_vaccination_administration)) |
            (is.na(lag(date_of_vaccination_administration, default = ref_date)))
        )[1]
      ),
      .groups = "keep"
    )

  # Calculate derived variables
  dat_processed <- left_join(
    dat_ordered %>%
      select(
        parent_id, child_id, clinic_id, randomisation_outcome, current_eligible_vaccination, vaxseq,
        date_vaccine_due, date_of_vaccination_administration, redcap_dattim, redcap_lastmod, any_optout, index_child
      ),
    first_change_adm_date,
    by = c("parent_id", "child_id")
  ) %>%
    mutate(
      current_eligible_vaccination = factor(current_eligible_vaccination, levels = c(2, 4, 6, 12, 18, 48)),
      age = as.integer(current_eligible_vaccination),
      date_due = date_vaccine_due,
      date_adm = if_else(is.na(chg_adm), structure(NA_real_, class = "Date"), date_of_vaccination_administration[chg_adm]),
      adm_m_due = as.numeric(date_adm - date_due),
      adm_m_due = if_else(adm_m_due < -28, NA_real_, adm_m_due),
      today_m_due = ref_date - date_due,
      past_due = today_m_due >= 28,
      past_cen = today_m_due >= 42,
      on_time = if_else(!past_due, NA_real_, if_else((past_due & is.na(adm_m_due)) | (past_due & adm_m_due > 28), 0, 1)),
      event = as.numeric(!(is.na(adm_m_due) | adm_m_due > 42)),
      tte = if_else(is.na(adm_m_due), as.numeric(today_m_due), as.numeric(adm_m_due)),
      ttec = if_else(tte > 42, 42, tte)
    )

  return(dat_processed)
}


#' Return index records (i.e. first record) for \code{parent_id}
#'
#' Primary analysis will be based on only index records for \code{parent_id}.
#'
#' @param dat The processed raw data; a \code{tibble}.
#' @return A \code{tibble} subset of \code{dat} with one row per \code{parent_id} corresponding to their index vaccination.
get_index_data <- function(dat) {
  # Restrict to index vaccinations and calculate epoch grouped into 4 week cohorts
  dat_index <- dat %>%
    filter(any_optout == 0) %>%
    group_by(parent_id) %>%
    filter(index_child) %>%
    filter(row_number() == 1) %>%
    ungroup() %>%
    arrange(date_due, date_adm) %>%
    mutate(
      id = 1:n(),
      clinic = as.numeric(fct_inorder(clinic_id)),
      # epoch_m = mondf(min(date_due), date_due) %/% 1 + 1,
      # epoch_m_rev = mondf(date_due, max(date_due)) %/% 1 + 1,
      epoch = as.numeric(max(date_due) - date_due) %/% 28 + 1
    ) %>%
    left_join(get_intervention_map(), by = "randomisation_outcome")
  return(dat_index)
}

#' Return index records which are at least 28 days past due
#'
#' @param dat The index data
#' @return A subset of \code{dat} with only those index vaccinations at least 28 days past due
get_past_due_data <- function(dat) {
  dat_pd <- dat %>%
    filter(past_due) %>%
    mutate(
      epoch = as.numeric(max(date_due) - date_due) %/% 28 + 1
    )
  return(dat_pd)
}

#' Identify the index child for each parent ID
#'
#' @param dat The current data set.
#' @return A `tibble` giving the index child ID of each parent ID
find_index_child <- function(dat) {
  dat %>%
    group_by(parent_id) %>%
    arrange(redcap_dattim, date_vaccine_due) %>%
    summarise(index_child_id = child_id[1])
}

#' Find duplicate index child records.
#'
#' @param dat The current data set.
#' @return A `tibble` with the duplicate child ID's and the corresponding multiple parent ID's.
find_duplicated_index_child <- function(dat) {
  indx_child <- find_index_child(dat)
  indx_child %>%
    dplyr::count(index_child_id) %>%
    filter(n > 1) %>%
    left_join(indx_child, by = "index_child_id")
}

#' De-duplicate the index records data
#'
#' De-duplicate the index records data, that is, for children who are the index child of two parents,
#' remove one of the parent records.
#' If one record has a corresponding vaccination, then that record is chosen, otherwise the first record is chosen.
#'
#' @param indx_dat The current index data set.
#' @param dat The current full data set.
#' @return A `tibble` giving the de-duplicated index data set
dedup_index_records <- function(indx_dat, dat) {
  dup_dat <- find_duplicated_index_child(dat)
  is_dup_dat <- dup_dat %>%
    select(index_child_id) %>%
    unique() %>%
    mutate(is_dup_child = TRUE)
  indx_dat %>%
    left_join(is_dup_dat, by = c("child_id" = "index_child_id")) %>%
    group_by(child_id) %>%
    mutate(
      any_change = any(!is.na(chg_adm)),
      select_flag = if_else(any_change, !is.na(chg_adm), row_number() == 1)
    ) %>%
    filter(select_flag == T) %>%
    ungroup()
}


#' Filter out index receipts known to be missing
#'
#' Due to an issue with MD software upates at sites: GUI, PLZ, PTK, SAL, SDS, WOW
#' Vaccine receipts were not obtained from approx 2022-06-01 to 2022-11-01.
#' This varied by site to some extent and really only affects 2 and 4 month vaccinations (due to the small gap time)
#' This function filters out records which are believed to be affected.
filter_missing_index_receipts <- function(indx_dat) {
  indx_dat %>%
    filter(
      !((current_eligible_vaccination %in% c(2, 4)) &
        (
          (clinic_id == "GUI") & between(date_vaccine_due, as.Date("2022-06-06") - 28, as.Date("2022-11-11") - 28) |
            (clinic_id == "PLZ") & between(date_vaccine_due, as.Date("2022-06-14") - 28, as.Date("2022-11-11") - 28) |
            (clinic_id == "PTK") & between(date_vaccine_due, as.Date("2022-05-30") - 28, as.Date("2022-11-11") - 28) |
            (clinic_id == "SAL") & between(date_vaccine_due, as.Date("2022-09-20") - 28, as.Date("2022-11-11") - 28) |
            (clinic_id == "SDS") & between(date_vaccine_due, as.Date("2022-06-16") - 28, as.Date("2022-11-11") - 28) |
            (clinic_id == "WOW") & between(date_vaccine_due, as.Date("2022-06-09") - 28, as.Date("2022-11-11") - 28)
        )
      )
    )
}

#' Return intervention mapping data.frame
#' Should permute the arms for blinding.
#'
#' @return A \code{data.frame} giving the intervention to arm mapping.
#' @export
get_intervention_map <- function() {
  intervention_map <- data.frame(
    randomisation_outcome = as.character(1:13),
    control = c(1, rep(0, 12)),
    framing = c(0, rep(1:4, times = 3)),
    timing = c(0, rep(1:3, each = 4)),
    arm = 0:12,
    arm_lab = sprintf("%02d", 0:12)
  )
  return(intervention_map)
}
