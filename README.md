# AuTOMATIC

Code and scripts used for AuTOMATIC trial.

Requires `.env` file with

```env
AUTOMATIC_URI = https://redcap.telethonkids.org.au/redcap/api/
AUTOMATIC_TOKEN = xxx
AUTOMATIC_RDS = \\shared.sydney.edu.au\research-data\PRJ-AuTOMATIC
```

where `xxx` is REDCap API token.

## Data

A copy of the raw REDCAP data is stored on the RDS as `redcap-data.qs`. This is a copy of the REDCAP database extracted using the REDCAP API without any modifications. There is also a `redcap-data.csv` version. See [here](R/data-raw.R).

This raw data will be transformed [(see here)](R/data-transform.R) to correct for record misalignemnt, other data issues, and necessary fields will be derived for use in summaries and modelling. 
My suggestion is to step through this process to observe the changes which are being made. At times, there are manual fixes to records.

The purpose of `R/data-middleware.R` is to run the data processing, as it was performed on the middleware, on the final raw data.
This will be used as a point of reference for any revised data processing which addresses data issues handled differently in the middleware.

See [data issues](notebooks/data-issues.qmd) for examples of the kinds of problems which occur in the data and how they have been addressed in preparation for the analyses.

## Detail

The interim analyses only investigated index vaccinations (the first vaccination occasion under which a parent was exposed to the intervention). This process excluded parents where the 2-month vaccination occurred more than 14 days prior to the due date, as they had no possibility of being exposed to any of the interventions (earliest timing is 14 days before the due date). For the final analyses, we wished to include *all* vaccination occasions for all children of all parents randomised. This means the data processing needs to handle complexity which was ignored for the interim analyses.

For this reason, for the final analyses, I decided to re-write the data processing to incorporate all vaccine occasions. In doing so, I've consulted what was done for the interims, but may have altered the processing slightly to (hopefully) better handle edge cases. Due to these changes to processing, the final index only analyses may use a slightly different analysis set than what would have been used under the original interim analyses processing.

## Interventions
