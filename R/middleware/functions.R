#------------------------
# functions.R
#------------------------

# Return first day of the month
fom <- function(x) as.Date(cut(x, "month"))
# Return the last day of the month
lom <- function(x) fom(as.Date(x)) %m+% months(1) - 1
# Create a "month number" from reference date
monnb <- function(d) {
  lt <- as.POSIXlt(as.Date(d, origin = "1900-01-01"))
  lt$year * 12 + lt$mon
}
# Difference between two dates in months
mondf <- function(d1, d2) {
  monnb(d2) - monnb(d1)
}


#' Multiply every column combination between two matrices
#'
#' Function is used for generating interactions between domain matrices.
#' Note that terms on matrix A change first, i.e. `out[, 1] = A[, 1]B[, 1]`, `out[, 2] = A[, 2]B[,1]` etc.
#'
#' @param A matrix 1
#' @param B matrix 2
#' @param sep Separation in column names.
#' @return Matrix of interactions between A and B
colwise_mult <- function(A, B, sep = ".") {
  out <- t(sapply(1:nrow(A), function(i) tcrossprod(A[i, ], B[i, ])))
  if (!is.null(dimnames(A)) & !is.null(dimnames(B))) {
    rownames(out) <- rownames(A)
    colnames(out) <- paste(colnames(A), rep(colnames(B), each = ncol(A)), sep = sep)
  }
  return(out)
}
colwise_mult2 <- function(A, B) {
  matrix(apply(A, 2, FUN = function(x) x * B), nrow(A), ncol(A) * ncol(B))
}



#' Intialise the interim log
#'
#' Intialises the interim log based on \code{trial_params} setting
#' dates, number of treatment arms and initial randomisation
#' probabilities.
#' Should only be called on first build.
#'
#' @param file The path for the interim log file
#'
#' @return NULL
init_interim_log <- function(file) {
  if (file.exists(file)) {
    stop("File already exists.")
  }
  warning(paste("Initialising", file))
  pars <- get_trial_params()
  tb <- tibble::tibble(
    interim_date = Sys.Date(),
    interim_num  = 0,
    n_analysed   = 0,
    n_randomised = 0,
    arm          = sprintf("%02d", 0:(pars$n_arms - 1)),
    alloc_prob   = pars$init_allocations,
    inactive     = 0
  ) %>%
    tidyr::gather(variable, value, -(interim_date:arm)) %>%
    tidyr::unite(temp, variable, arm) %>%
    tidyr::spread(temp, value)

  readr::write_csv(tb, file)

  return(invisible(NULL))
}



#' Read interim log file.
#'
#' @param file Path to interim log.
#' @return A \code{data.table} of interim log.
read_interim_log <- function(file) {
  if (!file.exists(file)) {
    warning(paste(file, "not found. Exiting session."))
    quit(status = 0)
  } else {
    return(readr::read_csv(file))
  }
}


#' Update the interim log file
#'
#' The purpose of the interim log file is to track the current
#' interim, allocation probabilities, and allocation indicators,
#' as well as record when interims were undertaken and with
#' what sample size.
#'
#' @param file The path to the interim log file
#' @param date The date of the interim analysis
#' @param interim The interim sequence number
#' @param n_analysed The sample size of index vaccines analysed
#' @param prob_alloc The allocation probability vector
#' @param is_alloc Flag indicating arms which will receive allocations up to the next interim.
#' @return NULL
update_interim_log <- function(file, date, interim, n_analysed, n_randomised, prob_alloc, inactive) {
  if (!file.exists(file)) {
    warning(paste(file, "not found. Exiting session."))
    quit(status = 0)
  }

  pars <- get_trial_params()
  tb <- tibble::tibble(
    interim_date = date,
    interim_num  = interim,
    n_analysed   = n_analysed,
    n_randomised = n_randomised,
    arm          = sprintf("%02d", 0:(pars$n_arms - 1)),
    alloc_prob   = prob_alloc,
    inactive     = inactive
  )
  tb <- tidyr::spread(
    tidyr::unite(
      tidyr::gather(tb, variable, value, -(interim_date:arm)),
      temp, variable, arm
    ),
    temp, value
  )
  readr::write_csv(tb, file, append = TRUE)
  return(invisible(NULL))
}


#' Generate an allocation sequence using mass-weighted urn.
#'
#' @param num_alloc Number of allocations to generate, i.e. length of sequence
#' @param alloc_prob Allocation probability to each arm
#' @param seed Seed for PRNG
#' @return A numeric vector sequence of arm allocations
generate_allocation_sequence <- function(num_alloc, alloc_prob, seed) {
  trial_par <- get_trial_params()
  set.seed(seed)
  alloc_seq <- mass_weighted_urn_design(alloc_prob, num_alloc, alpha = 12)$trt
  rm(.Random.seed, envir = .GlobalEnv) # Decouple future RN.
  return(alloc_seq)
}


#' Write allocation sequence to file
#'
#' @param file Filepath for allocation sequence file
#' @param alloc_seq The allocation sequence
#' @param interim Integer giving interim from which allocation was generated
#' @return NULL
write_allocation_sequence <- function(file, alloc_seq, interim) {
  seq_dat <- tibble::tibble(
    TRTNO = sprintf("%02d_%04d", interim, 1:length(alloc_seq)),
    RANDOMISATION_OUTCOME = alloc_seq
  )
  readr::write_csv(seq_dat, file)
  message(paste("New allocation sequence written to", file))
  return(invisible(NULL))
}


#' Read raw data
#'
#' @param file The path to the database data file.
#'
#' @return A \code{tibble}.
read_raw_data <- function(file) {
  if (!file.exists(file)) {
    warning(paste(file, "file not found."))
    quit(status = 1)
  } else {
    # dat <- readr::read_csv(file)
    dat <- readr::read_csv(
      file,
      na = c("null", "NA", ""),
      col_types = c(
        .default = "c",
        child_date_of_birth = "D",
        parent_postcode = "i",
        date_vaccine_due = "D",
        date_vaccine_due_clean = "D",
        expected_date_sms_sent = "D",
        expected_date_sms_sent_clean = "D",
        actual_date_sms_sent = "D",
        actual_date_sms_sent_clean = "D",
        date_of_vaccination_administration = "D",
        opted_out = "i"
      )
    )
  }
  if (nrow(dat) == 0) {
    warning(paste(file, "has no records."))
  }
  return(dat)
}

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
    mutate(any_optout = ifelse(any(opted_out == 1, na.rm = TRUE), 1, 0)) %>%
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
      date_due = date(date_vaccine_due),
      date_adm = date(if_else(
        is.na(chg_adm), structure(NA_real_, class = "Date"),
        date_of_vaccination_administration[chg_adm]
      )),
      adm_m_due = date_adm - date_due,
      today_m_due = ref_date - date_due,
      past_due = today_m_due >= 28,
      past_cen = today_m_due >= 42,
      on_time = if_else(
        !past_due, NA_real_,
        if_else((past_due & is.na(adm_m_due)) | (past_due & adm_m_due > 28), 0, 1)
      ),
      event = as.numeric(!(is.na(adm_m_due) | adm_m_due > 42)),
      tte = if_else(is.na(adm_m_due), as.numeric(today_m_due), as.numeric(adm_m_due)),
      ttec = if_else(tte > 42, 42, tte)
    )

  return(dat_processed)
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



filtered_missing_index_receipts <- function(indx_dat) {
  indx_dat %>%
    filter(
      ((current_eligible_vaccination %in% c(2, 4)) &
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


#' Return index records (i.e. first record) for \code{parent_id}
#'
#' Primary analysis will be based on only index records for \code{parent_id}.
#'
#' @param dat The processed raw data; a \code{tibble}.
#' @return A \code{tibble} subset of \code{dat} with one
#'  row per \code{parent_id} corresponding to their index vaccination.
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
    filter(select_flag == TRUE) %>%
    ungroup()
}

#' Create tibble of data to be used in primary analysis
#' @param dat The past due data
#' @return A formatted version of past due data for use in logistic regression
get_logistic_regression_data <- function(dat) {
  dat_lr <- dat %>%
    select(id, arm, control, framing, timing, age, clinic, epoch, on_time) %>%
    group_by(arm, control, framing, timing, age, clinic, epoch) %>%
    summarise(n = n(), y = sum(on_time), .groups = "drop")
  return(dat_lr)
}


#' Create tibble of data to be used in secondary analysis
#' @param dat The past due data
#' @return A formatted version of past due data for use in time-to-event regression
get_timetoevent_regression_data <- function(dat) {
  # Data for time-to-event model, only those past due date
  tte_seq <- expand_grid(id = dat %>% pull(id), time = seq(-14, 42, 1))
  # tte_seq <- expand_grid(id = dat %>% pull(id), time = seq(-21, 42, 1))
  dat_tte <- dat %>%
    select(id, arm, control, framing, timing, age, clinic, epoch, event, tte, ttec)
  dat_dtte <- left_join(tte_seq, dat_tte, by = "id") %>%
    filter(time <= ttec) %>%
    mutate(y = as.integer(ttec == time) * event) %>%
    group_by(arm, age, control, framing, timing, clinic, epoch, time) %>%
    summarise(n = n(), y = sum(y), .groups = "drop")
  return(dat_dtte)
}

#' Format get_logistic_regression_data() for use in Stan model
#'
#' @param dat Data from get_logistic_regression_data()
#' @return A list for use in Stan data argument.
make_stan_data_logistic <- function(dat) {
  # Design Matrices - treatments
  # Note that get_design() generates all the design matrices required for each model
  # It also defines the standard deviation parameters
  # see trial_params.R
  design <- get_design()
  Xdes <- design$X
  Wdes <- design$W

  # Stan data list
  standat_lr <- list(
    N = nrow(dat),
    nrX = nrow(Xdes),
    ncX = ncol(Xdes),
    nrW = nrow(Wdes),
    ncW = ncol(Wdes),
    M_clinic = max(dat$clinic),
    M_epoch = max(dat$epoch),
    arm = dat$arm + 1,
    age = dat$age,
    clinic = dat$clinic,
    epoch = dat$epoch,
    y = dat$y,
    n = dat$n,
    Xdes = Xdes,
    Wdes = Wdes,
    sd_trt = design$sd_trt,
    sd_age = rep(design$sd_age, ncol(Wdes)),
    sd_clinic = design$sd_clinic,
    sd_epoch = design$sd_epoch
  )
  return(standat_lr)
}

make_stan_data_logistic_sens2 <- function(dat) {
  design <- get_design()
  standat_lr <- make_stan_data_logistic(dat)
  Xdes <- design$X[, 1:2]
  standat_lr$ncX <- ncol(Xdes)
  standat_lr$Xdes <- Xdes
  standat_lr$sd_trt <- design$sd_trt[1:2]
  return(standat_lr)
}

make_stan_data_logistic_sens3 <- function(dat) {
  design <- get_design()
  standat_lr <- make_stan_data_logistic(dat)
  Xdes <- design$X[, 1:7]
  standat_lr$ncX <- ncol(Xdes)
  standat_lr$Xdes <- Xdes
  standat_lr$sd_trt <- design$sd_trt[1:7]
  return(standat_lr)
}

make_stan_data_logistic_sens4 <- function(dat) {
  design <- get_design()
  standat_lr <- make_stan_data_logistic(dat)
  Xdes <- design$X[, 1:4]
  standat_lr$ncX <- ncol(Xdes)
  standat_lr$Xdes <- Xdes
  standat_lr$sd_trt <- design$sd_trt[1:4]
  return(standat_lr)
}

make_stan_data_logistic_sens5 <- function(dat) {
  design <- get_design()
  standat_lr <- make_stan_data_logistic(dat)
  Xdes <- design$X[, c(1:2, 5:7)]
  standat_lr$ncX <- ncol(Xdes)
  standat_lr$Xdes <- Xdes
  standat_lr$sd_trt <- design$sd_trt[c(1:2, 5:7)]
  return(standat_lr)
}


#' Format get_timetoevent_regression_data() for use in Stan model
#'
#' @param dat Data from get_timetoevent_regression_data()
#' @return A list for use in Stan data argument.
make_stan_data_timetoevent <- function(dat, tt = 15) {
  # Design Matrices - treatments
  design <- get_design()

  Wdes <- design$W
  Zdes <- design$Z

  Xdestte <- design$Xdtte
  XdestteL <- design$XdtteL
  X <- do.call(rbind, lapply(1:nrow(dat), function(i) {
    XdestteL[[dat$arm[i] + 1]][dat$time[i] + tt, , drop = FALSE]
  }))

  standat_dtte <- list(
    N = nrow(dat),
    nrX = dim(XdestteL[[1]])[1],
    ncX = dim(XdestteL[[1]])[2],
    nsX = length(XdestteL),
    nrW = nrow(Wdes),
    ncW = ncol(Wdes),
    nrZ = nrow(Zdes),
    ncZ = ncol(Zdes),
    M_clinic = max(dat$clinic),
    M_epoch = max(dat$epoch),
    arm = dat$arm + 1,
    age = dat$age,
    time = dat$time + tt,
    clinic = dat$clinic,
    epoch = dat$epoch,
    y = dat$y,
    n = dat$n,
    Xdes = XdestteL,
    X = X,
    Wdes = Wdes,
    W = Wdes[dat$age, , drop = FALSE],
    Zdes = Zdes,
    Z = Zdes[dat$time + tt, , drop = FALSE],
    sd_trt = c(design$sd_trt, 2.5),
    sd_age = rep(design$sd_age, ncol(Wdes)),
    sd_clinic = design$sd_clinic,
    sd_epoch = design$sd_epoch,
    sd_time = design$sd_time
  )
}


make_stan_data_timetoevent_sens1 <- function(dat, tt = 15) {
  # Design Matrices - treatments
  design <- get_design(14)

  Wdes <- design$W
  W <- Wdes[dat$age, , drop = FALSE]
  Xdes <- design$XtvtrtfullL
  X <- do.call(rbind, lapply(1:nrow(dat), function(i) {
    Xdes[[dat$arm[i] + 1]][dat$time[i] + tt, , drop = FALSE]
  }))
  Zdes <- design$ZdesfullL
  Z <- do.call(rbind, lapply(1:nrow(dat), function(i) {
    Zdes[[dat$arm[i] + 1]][dat$time[i] + tt, , drop = FALSE]
  }))

  # ZL <- extract_sparse_parts(Z)
  # names(ZL) <- paste0("Z", names(ZL))
  # ZL <- c(ZL, list(
  #   "nZu" = length(ZL$Zu),
  #   "nZw" = length(ZL$Zw),
  #   "nZv" = length(ZL$Zv)
  # ))

  standat_dtte <- list(
    N = nrow(dat),
    S = ncol(design$Z),
    nrX = dim(Xdes[[1]])[1],
    ncX = dim(Xdes[[1]])[2],
    nsX = length(Xdes),
    nrW = nrow(Wdes),
    ncW = ncol(Wdes),
    nrZ = nrow(Zdes[[1]]),
    ncZ = ncol(Zdes[[1]]),
    M_clinic = max(dat$clinic),
    M_epoch = max(dat$epoch),
    age = dat$age,
    time = dat$time + tt,
    clinic = dat$clinic,
    epoch = dat$epoch,
    y = dat$y,
    n = dat$n,
    Xdes = Xdes,
    X = X,
    Wdes = Wdes,
    W = W,
    Zdes = Zdes,
    Z = Z,
    sd_trt = c(design$sd_tr, rep(2.5, 13)),
    sd_age = rep(design$sd_age, ncol(Wdes)),
    sd_clinic = design$sd_clinic,
    sd_epoch = design$sd_epoch,
    sd_time = design$sd_time,
    use_sparse = 0
  )
  return(c(standat_dtte))
}


make_stan_data_timetoevent_sens2 <- function(dat, tt = 15) {
  design <- get_design(14)

  # Group by timing
  tmp <- dat %>%
    group_by(age, control, timing, clinic, epoch, time) %>%
    summarise(n = sum(n), y = sum(y), .groups = "drop")

  # Design Matrices - treatments
  Wdes <- design$W
  W <- Wdes[tmp$age, , drop = FALSE]
  Xdes <- design$XtimL
  X <- do.call(rbind, lapply(1:nrow(tmp), function(i) {
    Xdes[[tmp$timing[i] + 1]][tmp$time[i] + tt, , drop = FALSE]
  }))
  Zdes <- design$ZtimL
  Z <- do.call(rbind, lapply(1:nrow(tmp), function(i) {
    Zdes[[tmp$timing[i] + 1]][tmp$time[i] + tt, , drop = FALSE]
  }))

  # ZL <- extract_sparse_parts(Z)
  # names(ZL) <- paste0("Z", names(ZL))
  # ZL <- c(ZL, list(
  #   "nZu" = length(ZL$Zu),
  #   "nZw" = length(ZL$Zw),
  #   "nZv" = length(ZL$Zv)
  # ))

  standat_dtte <- list(
    N = nrow(tmp),
    S = ncol(design$Z),
    nrX = dim(Xdes[[1]])[1],
    ncX = dim(Xdes[[1]])[2],
    nsX = length(Xdes),
    nrW = nrow(Wdes),
    ncW = ncol(Wdes),
    nrZ = nrow(Zdes[[1]]),
    ncZ = ncol(Zdes[[1]]),
    M_clinic = max(tmp$clinic),
    M_epoch = max(tmp$epoch),
    age = tmp$age,
    time = tmp$time + tt,
    clinic = tmp$clinic,
    epoch = tmp$epoch,
    y = tmp$y,
    n = tmp$n,
    Xdes = Xdes,
    X = X,
    Wdes = Wdes,
    W = W,
    Zdes = Zdes,
    Z = Z,
    sd_trt = c(design$sd_trt[c(1, 3, 3, 3)], rep(2.5, 4)),
    sd_age = rep(design$sd_age, ncol(Wdes)),
    sd_clinic = design$sd_clinic,
    sd_epoch = design$sd_epoch,
    sd_time = design$sd_time,
    use_sparse = 0
  )
  return(c(standat_dtte))
}



make_stan_data_timetoevent_sens3 <- function(dat, tt = 15) {
  # Design Matrices - treatments
  design <- get_design(14)

  Wdes <- design$WtvageL
  W <- do.call(rbind, lapply(1:nrow(dat), function(i) {
    Wdes[[dat$age[i]]][dat$time[i] + tt, , drop = FALSE]
  }))
  Xdes <- design$XdtteL
  X <- do.call(rbind, lapply(1:nrow(dat), function(i) {
    Xdes[[dat$arm[i] + 1]][dat$time[i] + tt, -14, drop = FALSE]
  }))
  Zdes <- design$ZtvagefullL
  Z <- do.call(rbind, lapply(1:nrow(dat), function(i) {
    Zdes[[dat$age[i]]][dat$time[i] + tt, , drop = FALSE]
  }))

  standat_dtte <- list(
    N = nrow(dat),
    S = ncol(design$Z),
    nrX = dim(Xdes[[1]])[1],
    ncX = dim(X)[2],
    nsW = length(Wdes),
    nrW = nrow(Wdes[[1]]),
    ncW = ncol(Wdes[[1]]),
    nrZ = nrow(Zdes[[1]]),
    ncZ = ncol(Zdes[[1]]),
    M_clinic = max(dat$clinic),
    M_epoch = max(dat$epoch),
    age = dat$age,
    time = dat$time + tt,
    clinic = dat$clinic,
    epoch = dat$epoch,
    y = dat$y,
    n = dat$n,
    Xdes = Xdes,
    X = X,
    Wdes = Wdes,
    W = W,
    Zdes = Zdes,
    Z = Z,
    sd_trt = design$sd_tr,
    sd_age = design$sd_age,
    sd_clinic = design$sd_clinic,
    sd_epoch = design$sd_epoch,
    sd_time = design$sd_time
  )
  return(standat_dtte)
}


plot_accrual <- function(dat, todaysdate) {
  accdat <- dat %>%
    select(date_vaccine_due) %>%
    group_by(date_vaccine_due) %>%
    summarise(n = n(), .groups = "drop") %>%
    mutate(cn = cumsum(n)) %>%
    ungroup()
  p <- ggplot(
    accdat,
    aes(date_vaccine_due, cn)
  ) +
    geom_step() +
    geom_vline(xintercept = todaysdate, linetype = 2) +
    labs(
      y = "Cumulative number of\nscheduled index vaccinations",
      x = "Date vaccine due"
    ) +
    scale_x_date(date_labels = "%b %Y") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  return(p)
}

plot_clinic_accrual <- function(dat, clinic_var, todaysdate) {
  accdat <- dat %>%
    filter(clinic_id == clinic_var) %>%
    select(date_vaccine_due) %>%
    group_by(date_vaccine_due) %>%
    summarise(n = n(), .groups = "drop") %>%
    mutate(cn = cumsum(n)) %>%
    ungroup()
  p <- ggplot(
    accdat,
    aes(date_vaccine_due, cn)
  ) +
    geom_step() +
    geom_vline(xintercept = todaysdate, linetype = 2) +
    labs(
      y = "Cumulative number of\nscheduled index vaccinations",
      x = "Date vaccine due",
      title = paste("Clinic:", clinic_var)
    ) +
    scale_x_date(date_labels = "%d %b %Y") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  return(p)
}



#' Eigen-decompose a constraining prior to create identifiable parameters
#'
#' @param X The design matrix
#' @param S The constraint matrix
#' @return The constrained design matrix
constrain_design <- function(X, S) {
  d <- ncol(X)
  r <- Matrix::rankMatrix(S)
  return(X %*% eigen(S)$vector[, 1:r])
}

#' Calculate probability best
#'
#' @param draws MC model draws for arm means
#' @param sampsize Sample size for each arm
#' @return A \code{tibble} giving posterior quantities of interest for each arm.
get_posterior_quantities <- function(draws, sampsize) {
  p_draws <- plogis(draws)
  map <- get_intervention_map()
  pars <- get_trial_params()
  arm_post_summ <- tibble(
    arm = 0:(pars$n_arms - 1),
    sampsize = sampsize,
    lor_mean = apply(draws, 2, mean),
    lor_variance = diag(var(draws)),
    lor_lower = HDInterval::hdi(draws)[1, ],
    lor_upper = HDInterval::hdi(draws)[2, ],
    p_mean = apply(p_draws, 2, mean),
    p_variance = diag(var(p_draws)),
    p_lower = HDInterval::hdi(p_draws)[1, ],
    p_upper = HDInterval::hdi(p_draws)[2, ],
    pbest = prob_best(draws),
    pbesttrt = c(NA, prob_best(draws[, -1])),
    pbeatctr = c(NA, col_comp(draws, 1, pars$delta)),
    inactive = c(FALSE, pbeatctr[-1] < pars$inactive_thres_ctr | pbest[-1] < pars$inactive_thres_sup),
    alloc_prob = brar(pbest, sampsize, lor_variance, inactive, pars$fix_ctrl_alloc)
  ) %>%
    left_join(
      map,
      by = "arm"
    )
  return(arm_post_summ)
}
