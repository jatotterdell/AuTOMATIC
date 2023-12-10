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
