# Run from the repository root, or give Rscript the full path to this file.
# Dispatch CLI modes from commandArgs(TRUE). No formal arguments. Returns the selected branch
#   value invisibly or prints status; files and console output are described in the README.
main <- function() {
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  root <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
  old_wd <- getwd()
  old_opts <- options(tarqet.simulation_dir = file.path(root, "simulation"),
                      tarqet.results_dir = file.path(root, "results"))
  on.exit({setwd(old_wd); options(old_opts)}, add = TRUE)
  setwd(root)
  args <- commandArgs(TRUE)
  mode <- if (length(args)) args[1] else "check"
  packages <- c("MASS", "quantreg", "rqPen", "ggplot2", "dplyr", "tidyr", "patchwork")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing packages: ", paste(missing, collapse = ", "),
                            ". Run Rscript scripts/install_dependencies.R first.")
  if (getRversion() < "4.1.0") stop("R >= 4.1.0 is required by the source syntax.")

  # Source one driver or plot script under the configured paths. Returns its evaluation
  #   environment, including any named plot objects.
  # file: one script filename relative to the simulation directory
  # output_dir: one directory path for outputs or existing plotting inputs
  run_source <- function(file, output_dir) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    options(tarqet.results_dir = normalizePath(output_dir))
    setwd(file.path(root, "simulation"))
    env <- new.env(parent = globalenv())
    sys.source(file.path(root, "simulation", file), envir = env)
    setwd(root)
    env
  }

  if (mode == "check") {
    manifest <- read.csv("MANIFEST.csv", stringsAsFactors = FALSE)
    stopifnot(all(file.exists(manifest$file)))
    observed <- unname(tools::md5sum(manifest$file))
    if (!identical(observed, manifest$md5)) stop("A packaged file differs from MANIFEST.csv.")
    files <- list.files("simulation", "\\.R$", full.names = TRUE)
    for (file in files) parse(file, keep.source = FALSE)
    source_files <- c("helpers_all.R", "simulate_data_homo.R", "matching_quantile.R", "QRTL_fast.R", "inference_fast.R")
    env <- new.env(parent = globalenv())
    for (file in source_files) sys.source(file.path("simulation", file), envir = env)
    stopifnot(all(vapply(c("quantile_match_step", "atrans_qr_multi_fast", "atrans_inference_fast"),
                        exists, logical(1), envir = env, inherits = FALSE)))
    for (file in list.files("data", "\\.rds$", full.names = TRUE)) {
      obj <- readRDS(file)
      cat(basename(file), ":", paste(class(obj), collapse = "/"),
          if (!is.null(dim(obj))) paste(dim(obj), collapse = " x ") else paste("length", length(obj)), "\n")
    }
    for (file in list.files("results", "\\.rds$", full.names = TRUE)) {
      obj <- readRDS(file)
      stopifnot(is.data.frame(obj))
      cat(basename(file), ":", nrow(obj), "saved result rows\n")
    }
    cat("File integrity, R parsing, dependency loading and supplied-data reading passed.\n")
    print(sessionInfo())
  } else if (mode %in% c("homogeneous", "heterogeneous")) {
    file <- if (mode == "homogeneous") "simulation_homo.R" else "simulation_hetero.R"
    target <- file.path(root, "output", mode)
    dir.create(target, recursive = TRUE, showWarnings = FALSE)
    writeLines(capture.output(sessionInfo()), file.path(target, "sessionInfo.txt"))
    run_source(file, target)
    cat("Simulation completed; outputs are in output/", mode, "/\n", sep = "")
  } else if (mode == "plots") {
    source_dir <- if (length(args) > 1) normalizePath(args[2], mustWork = TRUE) else file.path(root, "results")
    required <- c("res_homog_sd_grid.rds", "res_homog_M.rds", "res_hetero_M.rds", "res_hetero_g.rds")
    if (!all(file.exists(file.path(source_dir, required)))) stop("The selected results folder must contain all four result .rds files.")
    figures <- file.path(root, "output", "figures")
    dir.create(figures, recursive = TRUE, showWarnings = FALSE)
    home_env <- run_source("plot_simulation.R", source_dir)
    ggplot2::ggsave(file.path(figures, "homogeneous_heterogeneity.pdf"), home_env$p1, width = 11, height = 7)
    ggplot2::ggsave(file.path(figures, "homogeneous_sources.pdf"), home_env$p2, width = 11, height = 7)
    heter_env <- run_source("plot_simulation_hetero.R", source_dir)
    ggplot2::ggsave(file.path(figures, "heteroscedastic.pdf"), heter_env$combined_plot, width = 11, height = 7)
    cat("Plots saved in output/figures/.\n")
  } else if (mode == "data") {
    for (file in list.files("data", "\\.rds$", full.names = TRUE)) {
      cat("\n", basename(file), "\n", sep = "")
      str(readRDS(file), max.level = 1)
    }
  } else stop("Use: Rscript run.R check|homogeneous|heterogeneous|plots [results-directory]|data")
}
main()
