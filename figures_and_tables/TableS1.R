# Reconstructed from the published Table S.1 rows and the clinical covariates.
# Input is the eligible encounter cohort before the charge transformation.
source("../scripts/read_review_cohort.R", local = TRUE)
cohort <- read_review_cohort(require_portal = TRUE)
sites <- paste("Hospital", c(2, 1, 3, 4))  # published site column order
cohort <- cohort[cohort$Hospital_Name %in% sites, , drop = FALSE]
fields <- c("tele_flag", "AGE_ENC", "Gender", "Race_Ethnicity", "Marital_Status_new",
            "Primary_Insurance_cat", "income_cat", "CCI_cat", "patient_portal_activated",
            "distance_cat", "CCSR")
stopifnot(all(fields %in% names(cohort)), !anyNA(cohort[, fields]), is.numeric(cohort$AGE_ENC))
cohort$diagnosis_group <- ifelse(as.character(cohort$CCSR) %in% c("MBD002", "MBD005", "MBD014"),
                                "Mental-behavioral-health-related", "Other")
# The published CCI row combines the two lower categories. Require recognizable
# category labels or integer scores before assigning a threshold group.
cci <- trimws(as.character(cohort$CCI_cat))
low <- cci %in% c("0", "1", "2", "1-2", "1 to 2", "<3", "< 3")
high <- cci %in% c("3+", ">=3", ">= 3", "≥3", "≥ 3", "3 or more") |
  (grepl("^[0-9]+$", cci) & suppressWarnings(as.numeric(cci)) >= 3)
if (!all(low | high)) stop("Map the clinical CCI categories to <3 and >=3 before summarizing.")
cohort$CCI_cat <- ifelse(low, "<3", ">=3")
groups <- c(setNames(lapply(sites, function(site) {
  # site is one site label; return its encounter-row indices in the complete cohort.
  which(cohort$Hospital_Name == site)
}), sites), list(Overall = seq_len(nrow(cohort))))
fields[fields == "CCSR"] <- "diagnosis_group"
rows <- list()
for (field in fields) {
  x <- cohort[[field]]
  if (field == "AGE_ENC") {
    # idx is an integer vector of encounter rows. Return one mean (sample SD) string in years.
    value <- vapply(groups, function(idx) sprintf("%.1f (%.1f)", mean(x[idx]), sd(x[idx])), character(1))
    rows[[length(rows) + 1L]] <- data.frame(variable = field, category = "Mean (SD)", as.list(value), check.names = FALSE)
  } else {
    for (category in sort(unique(as.character(x)))) {
      # idx selects a site's encounters (or the full cohort). Return one count (within-column percent) string.
      value <- vapply(groups, function(idx) {
        count <- sum(as.character(x[idx]) == category)
        sprintf("%s (%.1f%%)", format(count, big.mark = ",", trim = TRUE), 100 * count / length(idx))
      }, character(1))
      rows[[length(rows) + 1L]] <- data.frame(variable = field, category = category, as.list(value), check.names = FALSE)
    }
  }
}
table_s1 <- do.call(rbind, rows)
names(table_s1)[-(1:2)] <- sprintf("%s (N=%d)", names(groups), lengths(groups))
print(table_s1, row.names = FALSE)

