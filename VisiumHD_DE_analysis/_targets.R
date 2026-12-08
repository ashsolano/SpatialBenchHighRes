# Pipeline entry point for the targets workflow.
# Run `targets::tar_make()` to execute or resume the pipeline.
# See README.md for an overview of the analysis.
library(targets)
library(tarchetypes)

# fresh clone might not have these folders
dir.create("output", showWarnings = FALSE)
dir.create("logs", showWarnings = FALSE)

# ---------------------------------------------------------------------------
# Crew controller setup (HPC scheduler configuration)
# ---------------------------------------------------------------------------
# Heavy targets are dispatched to an HPC job scheduler (SLURM here);
# lightweight bookkeeping runs locally. Controller names encode resource
# requests and are scheduler-agnostic: scheduler_{cpus}c{memory_gb}g.
# Assign one to a target via:
#   resources = tar_resources(crew = tar_resources_crew(controller = "scheduler_1c40g"))
#
# To run on another cluster, edit this section:
#   - other schedulers: replace crew_controller_slurm()/crew_options_slurm() in
#     create_controller() with the crew.cluster equivalents, e.g.
#     crew_controller_pbs()/crew_options_pbs() (cpus_per_task -> cores),
#     or the _sge / _lsf versions;
#     also replace / remove the use_hpc check accordingly.
#   - hpc_script_lines: environment setup run at the start of each job
#     (the module loads and library paths below are specific to the WEHI HPC).
# Without `sbatch` on the PATH, every controller falls back to a same-named
# local controller and the pipeline runs on a single machine (slow; the
# largest targets need up to 1 TB of RAM).
# ---------------------------------------------------------------------------
controller_local <- crew::crew_controller_local(
  name = "controller_local",
  workers = 3,
  retry_tasks = FALSE,
  seconds_idle = 10
)

hpc_script_lines <- "module load R/flexiblas/4.5.2 curl"
# SpotSweeper -> terra needs the GDAL/PROJ/netCDF/GEOS shared libraries at runtime
hpc_script_lines_geo <- c(
  hpc_script_lines,
  paste0(
    "export LD_LIBRARY_PATH=",
    paste(file.path("/stornext/System/data/software/rhel/9/base/tools",
      c("gdal/3.9.0/lib64", "proj/9.4.0/lib64", "netcdf/4.9.2/lib", "geos/3.12.1/lib64")),
      collapse = ":"),
    ":$LD_LIBRARY_PATH"
  )
)

# update this if you want to run on a cluster with a different scheduler
use_hpc <- nzchar(Sys.which("sbatch"))
create_controller <- function(
    cpus, memory_gb, name, workers = 10,
    seconds_idle = 10, seconds_timeout = 60,
    log_prefix = "crew_log",
    script_lines = hpc_script_lines) {
  if (missing(name)) {
    name <- sprintf("scheduler_%dc%dg", cpus, memory_gb)
  }
  if (!use_hpc) {
    return(crew::crew_controller_local(
      name = name, workers = 1, seconds_idle = seconds_idle
    ))
  }
  crew.cluster::crew_controller_slurm(
    name = name,
    workers = workers,
    seconds_idle = seconds_idle,
    seconds_timeout = seconds_timeout,
    options_cluster = crew.cluster::crew_options_slurm(
      script_lines = script_lines,
      memory_gigabytes_required = memory_gb,
      cpus_per_task = cpus,
      log_output = file.path("logs", sprintf("%s_%%A.txt", log_prefix)),
      log_error = file.path("logs", sprintf("%s_%%A.txt", log_prefix))
    )
  )
}

controllers <- do.call(crew::crew_controller_group,
  list(
    controller_local,
    create_controller(1, 20),
    create_controller(2, 40),
    create_controller(1, 40),
    create_controller(1, 80),
    create_controller(4, 80),
    create_controller(1, 120),
    create_controller(4, 120),
    create_controller(32, 500),
    create_controller(1, 500),
    create_controller(1, 1000),
    create_controller(1, 20,
      name = "scheduler_1c20g_geo",
      workers = 12, # one per SpotSweeper branch (4 samples x 3 metrics)
      script_lines = hpc_script_lines_geo
    )
  )
)

# ---------------------------------------------------------------------------
# Global pipeline options
# ---------------------------------------------------------------------------
# packages: loaded on every worker before executing a target.
# format = "qs": serialize results with the qs package (fast + compact).
# storage/retrieval = "worker": workers write/read their own results directly,
#   avoiding shipping large objects back through the main process.
# ---------------------------------------------------------------------------
tar_option_set(
  packages = c(
    "tibble", "SpatialExperiment", "RColorBrewer", "gridExtra",
    "grDevices", "SingleCellExperiment", "ggplot2",
    # tidyverse core packages (previously the "tidyverse" meta-package, which
    # additionally installs web/auth/import deps such as googledrive,
    # googlesheets4, reprex, haven, rvest, dbplyr — none used by this pipeline).
    # These are exactly the packages library(tidyverse) attaches, so worker
    # behaviour is unchanged; only the locked dependency set is smaller.
    "dplyr", "tidyr", "readr", "purrr", "stringr", "forcats", "lubridate",
    "scater", "scran", "ggspavis", "limma", "edgeR", "cowplot",
    "patchwork"
  ),
  format = "qs",
  # memory = "transient", garbage_collection = TRUE,
  storage = "worker", retrieval = "worker",
  error = "stop",
  controller = controllers,
  resources = tar_resources(
    crew = tar_resources_crew(controller = "controller_local"),
  )
)
# Source all helper functions in R/ into the pipeline environment.
tar_source()

# Auto-discover and evaluate every *.R file in targets/.
# Each file must return a list() of tar_target() calls; those lists are
# concatenated here to form the complete set of pipeline targets.
unlist(
  lapply(
    X = list.files(
      path = file.path("targets"),
      pattern = "\\.R$",
      full.names = TRUE,
      all.files = TRUE,
      recursive = TRUE
    ),
    FUN = function(path) {
      eval(
        expr = parse(text = readLines(con = path, warn = FALSE)),
        envir = targets::tar_option_get(name = "envir")
      )
    }
  )
)
