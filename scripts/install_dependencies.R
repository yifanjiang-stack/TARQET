# Install missing direct dependencies. The release versions are recorded in software-versions.csv.
packages <- c("MASS", "quantreg", "rqPen", "ggplot2", "dplyr", "tidyr", "patchwork",
              "readr", "forcats", "moments", "knitr")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
stopifnot(all(vapply(packages, requireNamespace, logical(1), quietly = TRUE)))
print(sessionInfo())
