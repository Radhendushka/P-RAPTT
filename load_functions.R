## Load definitions only. Run from the repository root.
## No data, simulation, installation, or file output is triggered.
local({
  files <- c(
    "raptt_projection_haar.R",
    "raptt_projection_permuted_block.R",
    "raptt_aggregate.R",
    "sample_allocations.R",
    "allocation_contrasts.R",
    "praptt_aggregates.R",
    "praptt_one_run.R",
    "check_test_settings.R",
    "check_test_data.R",
    "praptt_test.R",
    "raptt_cutoff.R",
    "raptt_calibrate.R",
    "raptt_test.R"
  )
  for (f in files) source(file.path("R", f), local = .GlobalEnv)
})
