# R/paths.R
# ------------------------------------------------------------------------------
# Project path helpers using here::here()
#
# Project:
#   PAGES CoralHydro2k Seawater d18O and salinity analysis
#
# Purpose:
#   Define all project directories and output file paths in one central file.
#   This keeps the notebooks reproducible and prevents hard-coded local paths
#   from being scattered across the project.
#
# Design:
#   1. Raw downloaded files are stored under data/raw/.
#   2. Source metadata and provenance files are stored under data/metadata/.
#   3. Processed, derived tables are stored under data/processed/.
#   4. Figures, diagnostic plots, and QA tables are stored under outputs/.
#   5. Raw source files are never overwritten by processing notebooks.
# ------------------------------------------------------------------------------

create_project_directories <- function() {
  if (!requireNamespace("here", quietly = TRUE)) {
    stop(
      "Package 'here' is required. Install it with install.packages('here').",
      call. = FALSE
    )
  }
  
  required_directories <- c(
    here::here("data", "raw", "coralhydro2k_seawater"),
    here::here("data", "metadata", "coralhydro2k_seawater"),
    here::here("data", "processed", "coralhydro2k_seawater"),
    here::here("outputs", "figures"),
    here::here("outputs", "tables"),
    here::here("outputs", "reports"),
    here::here("docs"),
    here::here("references")
  )
  
  invisible(lapply(
    required_directories,
    dir.create,
    recursive = TRUE,
    showWarnings = FALSE
  ))
  
  missing_directories <- required_directories[!dir.exists(required_directories)]
  
  if (length(missing_directories) > 0) {
    stop(
      "The following required directories could not be created:\n",
      paste(missing_directories, collapse = "\n"),
      call. = FALSE
    )
  }
  
  invisible(required_directories)
}

get_project_paths <- function() {
  if (!requireNamespace("here", quietly = TRUE)) {
    stop(
      "Package 'here' is required. Install it with install.packages('here').",
      call. = FALSE
    )
  }
  
  list(
    raw_dir = here::here("data", "raw", "coralhydro2k_seawater"),
    metadata_dir = here::here("data", "metadata", "coralhydro2k_seawater"),
    processed_dir = here::here("data", "processed", "coralhydro2k_seawater"),
    figures_dir = here::here("outputs", "figures"),
    tables_dir = here::here("outputs", "tables"),
    reports_dir = here::here("outputs", "reports"),
    docs_dir = here::here("docs"),
    references_dir = here::here("references"),
    
    noaa_metadata_json = here::here(
      "data", "metadata", "coralhydro2k_seawater",
      "noaa_study_34575_metadata.json"
    ),
    
    download_manifest = here::here(
      "data", "metadata", "coralhydro2k_seawater",
      "download_manifest.csv"
    ),
    
    citation_notes = here::here(
      "data", "metadata", "coralhydro2k_seawater",
      "citation_notes.txt"
    ),
    
    citation_bib = here::here(
      "references",
      "citation.bib"
    ),
    
    raw_seawater_csv = here::here(
      "data", "raw", "coralhydro2k_seawater",
      "pages_coralhydro2k_seawater_d18o_v1_0_0.csv"
    ),
    
    raw_noaa_template = here::here(
      "data", "metadata", "coralhydro2k_seawater",
      "pages_coralhydro2k_seawater_d18o_v1_0_0_noaa_template.txt"
    ),
    
    metadata_fields_xlsx = here::here(
      "data", "metadata", "coralhydro2k_seawater",
      "essd_table_1_metadata_fields.xlsx"
    ),
    
    controlled_vocab_xlsx = here::here(
      "data", "metadata", "coralhydro2k_seawater",
      "essd_table_2_controlled_vocabularies.xlsx"
    ),
    
    supplement_pdf = here::here(
      "data", "metadata", "coralhydro2k_seawater",
      "essd_18_1921_2026_supplement_data_use_policies.pdf"
    ),
    
    data_use_policy_notes = here::here(
      "data", "metadata", "coralhydro2k_seawater",
      "data_use_policy_notes.txt"
    ),
    
    processed_seawater_csv = here::here(
      "data", "processed", "coralhydro2k_seawater",
      "coralhydro2k_seawater_d18o_salinity_clean.csv"
    ),
    
    full_metadata_csv = here::here(
      "data", "processed", "coralhydro2k_seawater",
      "coralhydro2k_seawater_full_metadata_clean.csv"
    ),
    
    processing_decisions_csv = here::here(
      "data", "processed", "coralhydro2k_seawater",
      "coralhydro2k_processing_decisions.csv"
    ),
    
    summary_table_csv = here::here(
      "outputs", "tables",
      "coralhydro2k_seawater_quicklook_summary.csv"
    ),
    
    raw_column_audit_csv = here::here(
      "outputs", "tables",
      "coralhydro2k_raw_column_audit.csv"
    ),
    
    filter_accounting_csv = here::here(
      "outputs", "tables",
      "coralhydro2k_filter_accounting.csv"
    ),
    
    missingness_summary_csv = here::here(
      "outputs", "tables",
      "coralhydro2k_missingness_summary.csv"
    ),
    
    salinity_units_summary_csv = here::here(
      "outputs", "tables",
      "coralhydro2k_salinity_units_summary.csv"
    ),
    
    flag_summary_csv = here::here(
      "outputs", "tables",
      "coralhydro2k_flag_summary.csv"
    ),
    
    metadata_documentation_summary_csv = here::here(
      "outputs", "tables",
      "coralhydro2k_metadata_documentation_summary.csv"
    ),
    
    depth_class_summary_csv = here::here(
      "outputs", "tables",
      "coralhydro2k_depth_class_summary.csv"
    ),
    
    quicklook_figure_png = here::here(
      "outputs", "figures",
      "coralhydro2k_seawater_d18o_salinity_quicklook.png"
    ),
    
    map_figure_png = here::here(
      "outputs", "figures",
      "coralhydro2k_seawater_sampling_map.png"
    ),
    
    depth_distribution_figure_png = here::here(
      "outputs", "figures",
      "coralhydro2k_depth_distribution.png"
    ),
    
    year_distribution_figure_png = here::here(
      "outputs", "figures",
      "coralhydro2k_collection_year_distribution.png"
    ),
    
    d18o_salinity_by_depth_figure_png = here::here(
      "outputs", "figures",
      "coralhydro2k_d18o_salinity_by_depth_class.png"
    ),
    
    salinity_temperature_figure_png = here::here(
      "outputs", "figures",
      "coralhydro2k_salinity_temperature.png"
    ),
    
    d18o_temperature_figure_png = here::here(
      "outputs", "figures",
      "coralhydro2k_d18o_temperature.png"
    ),
    
    d18o_d2h_figure_png = here::here(
      "outputs", "figures",
      "coralhydro2k_d18o_d2h.png"
    ),
    
    repository_next_steps_md = here::here(
      "docs",
      "next_steps.md"
    )
  )
}
