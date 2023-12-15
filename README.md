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

See [data issues](notebooks/data-issues.qmd) for examples of the kinds of problems which occur in the data and which have been addressed to the best of my ability.
