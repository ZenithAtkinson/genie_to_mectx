# genie_mectx_analysis

Runs the [mectx](https://cran.r-project.org/package=mectx) R package (MEC-TX) on the AACR Project GENIE BPC
non-small cell lung cancer (NSCLC) cohort: converts the data, clusters the treatment timelines and makes the figures.

was unsure about pateint data requirements so i just omitted it all wit the .gitignore
## Running it

Run these in order, from this folder:

```
Rscript 1_genie_to_mectx.R path/to/regimen_cancer_level_dataset.csv
Rscript 2_run_mectx.R
Rscript 3_figures.R
```

| Script | What it does |
|---|---|
| `1_genie_to_mectx.R` | Converts the GENIE BPC regimen file into MEXTC input format |
| `2_run_mectx.R` | Runs MECTX with its default settings (k = 3 to 20) |
| `3_figures.R` | Makes the k = 5 figures: treatment timelines, UMAP, survival |

`drug_class_map.csv` : treatment categorires

Everything is saved in `output/`, but not tracked on git

Needs: mectx, dplyr, ggplot2, patchwork and survival
## Expected results

1,283 patients and 5,749 drug records go in, and 1,239 patients are clustered. At k = 5:

| Cluster | Patients |
|---|---|
| c1 Investigational | 133 |
| c2 Long targeted | 112 |
| c3 Long chemo | 126 |
| c4 Short targeted | 126 |
| c5 Short chemo | 742 |

Median overall survival is 6.4 years for c2 and 2.5 years for c4 (HR 0.20, 95% CI 0.14-0.30).

The UMAP can look slightly different from one computer to another. The clusters don't depend on it.

## How GENIE BPC maps to mectx

| mectx input | From GENIE BPC |
|---|---|
| `sample` | `record_id` |
| `Medication` | `drugs_drug_1` to `5`, the text before `(` |
| `treatment_group` | category from `drug_class_map.csv` |
| `AgeAtMedStart` | `dx_drug_start_int_N` |
| `AgeAtMedStop` | `dx_drug_end_int_N`, or `dx_drug_end_or_lastadm_int_N` if there is no end date |
| `AgeAtLastContact`, `diagsurvtime` | `dx_drug_start_int_1 + tt_os_d1_days` |
| `status` | `os_d_status` (1 = died) |

Times are converted from days to years since diagnosis. mectx expects ages, but it only uses the differences (correct?)

## Drug categories

Categories are based on each drug's WHO ATC code, looked up with the NLM RxClass API. The `reason` column in
`drug_class_map.csv` explains each one, and `judgement_call` marks drugs whose ATC code didn't settle it.

Small molecules (TKIs) are counted as Targeted, together with targeted antibodies. To keep them separate, set
`MERGE_TARGETED <- FALSE` in step 1 in case this is an issue. Then itll differ from the ones above

## Things to know and bonus variables

- **Single-day records:** mectx drops drugs that start and end on the same day (491 records). 44 patients have no
  other records, so they are left out. `KEEP_SINGLE_DAY_RECORDS <- TRUE` keeps them
- **Investigational drugs:** GENIE BPC gives no end date for these, so mectx runs them until last contact. This is
  what creates cluster c1. `INVESTIGATIONAL_DAYS <- 28` limits them to one 4-week bin
- **Survival:** patients can only be in a long treatment cluster if they lived long enough to get that treatment
  (immortal time/survivor bias), so the survival difference is descriptive, not a treatment effect
