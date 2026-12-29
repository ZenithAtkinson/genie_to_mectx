#convert GENIE BPC lung cancer (NSCLC) regimen data into the input format of the mectx package
#run command:
#   Rscript 1_genie_to_mectx.R path/to/regimen_cancer_level_dataset.csv
# writes output/med_data.csv (one row per drug) and output/metadata.csv (one row per patient)

suppressPackageStartupMessages(library(dplyr))

# settings with defaults
INDEX_CANCER_ONLY       <- TRUE   # only use regimens given for the index (lung) cancer
MERGE_TARGETED          <- TRUE   # count small molecules (TKIs) as Targeted. FALSE = keep them separate
KEEP_SINGLE_DAY_RECORDS <- FALSE  # TRUE = keep drugs that start and end on the same day (mectx drops them)
INVESTIGATIONAL_DAYS    <- NA     # length of investigational drugs, which have no end date (28 = one mectx bin), NA = mectx runs them until last contact

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) stop("usage: Rscript 1_genie_to_mectx.R path/to/regimen_cancer_level_dataset.csv")
dir.create("output", showWarnings = FALSE)

raw <- read.csv(args[1], na.strings = c("", "NA"))
if (INDEX_CANCER_ONLY) raw <- filter(raw, redcap_ca_index == "Yes")

drug_map <- read.csv("drug_class_map.csv")
drug_map$category <- if (MERGE_TARGETED) drug_map$mectx_category else drug_map$atc_category

# one row per drug 
# each GENIE row is a regimen. all times are days since diagnosis
drugs <- bind_rows(lapply(1:5, function(n) {
  data.frame(
    sample       = raw$record_id,
    drug         = raw[[paste0("drugs_drug_", n)]],
    start        = raw[[paste0("dx_drug_start_int_", n)]],
    # using last administration date if there is no end date
    end          = coalesce(raw[[paste0("dx_drug_end_int_", n)]], raw[[paste0("dx_drug_end_or_lastadm_int_", n)]]),
    last_contact = raw$dx_drug_start_int_1 + raw$tt_os_d1_days
  )
})) %>%
  filter(!is.na(drug), !is.na(start)) %>%
  mutate(drug = toupper(trimws(sub("\\(.*", "", drug))))   # "Carboplatin(Paraplatin,...)" -> "CARBOPLATIN"

# stop if drug has no category
unmapped <- setdiff(drugs$drug, drug_map$drug)
if (length(unmapped) > 0) stop("not in drug_class_map.csv: ", paste(unmapped, collapse = ", "))

# optional stuff for the investigational drugs
if (KEEP_SINGLE_DAY_RECORDS) drugs$end <- pmax(drugs$end, drugs$start + 1)
if (!is.na(INVESTIGATIONAL_DAYS)) {
  inv <- drugs$drug == "INVESTIGATIONAL DRUG"
  drugs$end[inv] <- drugs$start[inv] + INVESTIGATIONAL_DAYS
}

#  MECTX format 
med_data <- drugs %>%
  group_by(sample) %>%
  mutate(last_contact = max(last_contact, na.rm = TRUE)) %>%
  ungroup() %>%
  transmute(
    sample,
    Medication       = drug,
    treatment_group  = drug_map$category[match(drug, drug_map$drug)],
    AgeAtMedStart    = start / 365.25,
    AgeAtMedStop     = end / 365.25,
    Age.At.Specimen.Collection = NA_real_,   # mectx needs this column(?), but this analysis doesnt use it
    AgeAtLastContact = last_contact / 365.25
  )

# survival for each patient: years from diagnosis, and status (1=died, 0=alive)
metadata <- raw %>%
  group_by(sample = record_id) %>%
  summarise(diagsurvtime = max(dx_drug_start_int_1 + tt_os_d1_days, na.rm = TRUE) / 365.25, #year including leaps
            status = first(os_d_status))

write.csv(med_data, "output/med_data.csv", row.names = FALSE)
write.csv(metadata, "output/metadata.csv", row.names = FALSE)
cat(nrow(metadata), "patients,", nrow(med_data), "drug records saved in output/\n")
