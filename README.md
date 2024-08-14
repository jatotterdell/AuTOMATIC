# AuTOMATIC

Code and scripts used for AuTOMATIC trial.

Requires `.env` file with

```env
AUTOMATIC_URI = https://redcap.telethonkids.org.au/redcap/api/
AUTOMATIC_TOKEN = xxx
AUTOMATIC_RDS = \\shared.sydney.edu.au\research-data\PRJ-AuTOMATIC
```

where `xxx` is REDCap API token and `AUTOMATIC_RDS` is the RDS path.

## Trial Events

Randomisation was switched off on 2024-02-26, and so the last randomised parents had children with a vaccination due date of 2024-03-25.
To capture follow-up of these vaccinations, the data needed to continue syncronisation with SmartVax.
Therefore, the raw data contains vaccinations due after this date.
However, such occasions should not be counted as they may have insufficient follow-up to be observed.

The REDCap database was locked on 2024-05-11.

The control arm was dropped from the trial on 2021-12-17 following the 3rd interim analysis.
This was due to two decision critera being met: one arm was deemed effective compared to control (Pr 0.997 > 0.995) and on average, receiving a message was deemed better than no message (Pr 0.996 > 0.995).
Following this date, no new parents were assigned to the control arm.
Parents who were allocated to control prior to it being dropped continue to receive no messages for subsequent vaccinations.

## Data

A copy of the raw REDCAP data is stored on the RDS as `redcap-data.qs`.
This is a copy of the REDCAP database extracted using the REDCAP API without any modifications.
There is also a `redcap-data.csv` version.
See code [here](R/data/data-raw.R).
This does not need to be run, as the final version of the raw data has been extracted.

This raw data will be transformed [(see here)](R/data/data-transform.R) to correct for record misalignemnt, other data issues, and necessary fields will be derived for use in summaries and modelling.
My suggestion is to step through this process to observe the changes which are being made.
At times, there are manual fixes to records.

The purpose of `R/data/data-middleware.R` is to run the data processing, as it was performed on the middleware, on the final raw data.
This will be used as a point of reference for any revised data processing which addresses data issues thay may have been handled differently in the middleware.

The dataset used for analyses is derived in `R/data/data-analysis.R`.

See [data issues](notebooks/data-issues.qmd) for examples of the kinds of problems which occur in the data and how they have been addressed in preparation for the analyses.

## Modelling

Analyses use Bayesian models. Scripts which run the analyses are in `R/analyses/primary` (for the binary on-time vaccination outcome) and `R/analyses/time-to-event` (for the secondary time-to-event outcome). These are barebones scripts which are used only to generate posterior samples and store those samples. Some of the models are very time consuming to run (in particular the time-to-event analyses).

## Notebooks

Some expository data checks are reported in `notebooks/data`.
Descriptive summaries and model results are reported in various notebooks in `notebooks/analyses`.

## Results

The most detailed results of the data analyses will be on the analysis site pages [available here](https://pages.github.sydney.edu.au/jtot3728/AuTOMATIC/).
This is to keep track of all exploratory analyses and model criticism.
The most relevant details will be presented in a separate report `reports/automatic-results.qmd`.

## Detail

The interim analyses only investigated index vaccinations (the first vaccination occasion under which a parent was exposed to the intervention).
This process excluded parents where the 2-month vaccination occurred more than 14 days prior to the due date, as they had no possibility of being exposed to any of the interventions (earliest timing is 14 days before the due date). For the final analyses, we wished to include *all* vaccination occasions for all children of all parents randomised.
This means the data processing needs to handle complexity which was ignored for the interim analyses.

For this reason, for the final analyses, I decided to re-write the data processing to incorporate all vaccine occasions.
In doing so, I've consulted what was done for the interims, but may have altered the processing slightly to (hopefully) better handle edge cases.
Due to these changes to processing, the final index only analyses may use a slightly different analysis set than what would have been used under the original interim analyses processing.

## Interventions

For reference, the intervention mapping is

- 0 - control (no SMS message)
- 1, 2, 3, 4 - SMS sent 14 days before due date
- 5, 6, 7, 8 - SMS sent on the due date
- 9, 10, 11, 12 - SMS sent 7 days after the due date

where the messages are:

- 1, 5, 9 - neutral
- 2, 6, 10 - positive
- 3, 7, 11 - negative
- 4, 8, 12 - social norm

## Randomisation Lists

Randomisation lists were updated on the following dates:

```sh
2021-01-12 10:29:11
2021-08-18 04:04:19
2021-10-09 04:05:50
2021-12-18 04:20:35
2022-02-08 04:10:41 (error which was corrected two days later)
2022-02-10 10:56:40
2022-03-29 04:20:20
2022-05-19 04:20:35
2022-06-28 04:27:19
2022-08-10 04:30:51
2022-09-22 04:35:30
2022-11-25 04:36:48
2023-01-08 04:39:35
2023-02-24 04:42:23
2023-04-21 04:48:16
2023-06-24 04:51:32
2023-08-23 04:54:32
2023-11-04 05:00:00
```

The actual randomisation records themselves are stored in a PostgreSQL dump file on the USyd RDS

```sh
automatic-platinumc-vm-archive/data/dbbackups/automatic-platinumc-dbs-2024-05-13-final-backup.sql
```

To access you'll need to setup PostgreSQL locally.
I moved the dump file to `/var/lib/postgres` and ran

```sh
createdb admin
psql admin < automatic-platinumc-dbs-2024-05-13-final-backup.sql
psql --list
```

To query, I gave my PostgreSQL user permissions

```sh
psql automatic
GRANT ALL PRIVILEGES ON ALL TABLES IN SCHEMA public TO 'user_name';
```
