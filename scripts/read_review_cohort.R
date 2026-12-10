# Read the restricted encounter CSV named by TARQET_COHORT_CSV. require_portal
# is a scalar logical set by the table scripts. Return one data-frame row per
# input row, with Hospital_Name coded as Hospital 1 through Hospital 4 and,
# when requested, the original portal field named patient_portal_activated.
read_review_cohort <- function(require_portal = FALSE) {
  path <- Sys.getenv("TARQET_COHORT_CSV", unset = "cohort1.csv")
  cohort <- readr::read_csv(path, show_col_types = FALSE)
  if (!"Hospital_Name" %in% names(cohort)) stop("The CSV needs a Hospital_Name column.")

  labels <- paste("Hospital", 1:4)
  codes <- Sys.getenv(paste0("TARQET_HOSPITAL_", 1:4), unset = NA_character_)
  use_default <- is.na(codes)
  codes[use_default] <- labels[use_default]
  if (any(!nzchar(codes)) || anyDuplicated(codes)) stop("Use four distinct, non-empty site codes.")
  index <- match(cohort$Hospital_Name, codes)
  if (all(is.na(index))) stop("No study sites matched. Check the site codes in the README.")
  if (require_portal && !all(1:4 %in% index)) stop("The table scripts require all four study sites.")
  # Keep other rows for pooled factor coding. The clinical scripts select the four study sites.
  cohort$Hospital_Name <- labels[index]

  if (require_portal) {
    field <- Sys.getenv("TARQET_PORTAL_COLUMN", unset = "patient_portal_activated")
    if (!field %in% names(cohort)) stop("Set TARQET_PORTAL_COLUMN to the portal field in your CSV.")
    if (field != "patient_portal_activated" && "patient_portal_activated" %in% names(cohort)) {
      stop("Two columns would have the name patient_portal_activated. Check TARQET_PORTAL_COLUMN.")
    }
    names(cohort)[match(field, names(cohort))] <- "patient_portal_activated"
  }
  cohort
}
