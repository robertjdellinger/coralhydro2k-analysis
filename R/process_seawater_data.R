# R/process_seawater_data.R
# ------------------------------------------------------------------------------
# Processing helpers for CoralHydro2k seawater d18O data
#
# Project:
#   PAGES CoralHydro2k Seawater d18O and salinity workflow
#
# Research purpose:
#   Create transparent, analysis-ready tables for exploring relationships among
#   seawater d18O, salinity, d2H, temperature, depth, sample metadata, quality
#   flags, and provenance fields.
#
# Scientific caution:
#   This script performs structural cleaning and quality-control flagging, not
#   final scientific filtering. It standardizes column names, trims whitespace,
#   converts common missing-value tokens to NA, selects relevant variables, and
#   applies one minimal inclusion rule when requested.
#
#   It does not impose basin filters, depth restrictions, salinity-unit
#   harmonization, outlier removal, water-mass classification, evaporation-flag
#   filtering, or isotope-correction decisions. Those choices should be made in
#   analysis-specific scripts and justified from the scientific question.
# ------------------------------------------------------------------------------

clean_text_value <- function(x) {
  # Convert values to character, trim whitespace, and standardize common
  # missing-value tokens found in tabular source files.
  x <- as.character(x)
  x <- trimws(x)
  x[x %in% c("", "NA", "N/A", "NaN", "nan", "NAN", "NULL", "null", "None", "none")] <- NA_character_
  x
}

clean_column_names <- function(column_names) {
  # NOAA field names can include line breaks and repeated whitespace.
  # Clean only the in-memory names, never the raw source file.
  column_names <- gsub("\n", " ", column_names)
  column_names <- gsub("\\s+", " ", column_names)
  trimws(column_names)
}

find_matching_column <- function(data, patterns, required = TRUE, description = "column") {
  # Search for the first column matching any supplied regular expression.
  column_names <- names(data)
  searchable_names <- clean_column_names(column_names)
  
  for (pattern in patterns) {
    matched_index <- grep(
      pattern = pattern,
      x = searchable_names,
      ignore.case = TRUE
    )
    
    if (length(matched_index) > 0) {
      return(column_names[[matched_index[[1]]]])
    }
  }
  
  if (required) {
    stop(
      "Could not identify required ", description, ".\n\n",
      "Available columns are:\n",
      paste(column_names, collapse = ", "),
      call. = FALSE
    )
  }
  
  NA_character_
}

extract_optional_character <- function(data, column_name) {
  if (!is.na(column_name)) {
    clean_text_value(data[[column_name]])
  } else {
    rep(NA_character_, nrow(data))
  }
}

extract_optional_numeric <- function(data, column_name) {
  if (!is.na(column_name)) {
    suppressWarnings(as.numeric(clean_text_value(data[[column_name]])))
  } else {
    rep(NA_real_, nrow(data))
  }
}

extract_optional_integer <- function(data, column_name) {
  if (!is.na(column_name)) {
    suppressWarnings(as.integer(clean_text_value(data[[column_name]])))
  } else {
    rep(NA_integer_, nrow(data))
  }
}

read_raw_seawater_data <- function(csv_path) {
  # Read the raw NOAA CSV. The source file is not modified.
  if (!requireNamespace("readr", quietly = TRUE)) {
    stop(
      "Package 'readr' is required. Install it with install.packages('readr').",
      call. = FALSE
    )
  }
  
  if (!file.exists(csv_path)) {
    stop("Input CSV does not exist at: ", csv_path, call. = FALSE)
  }
  
  raw_data <- readr::read_csv(
    file = csv_path,
    show_col_types = FALSE,
    guess_max = 100000,
    na = c("", "NA", "N/A", "NaN", "nan", "NAN", "NULL", "null", "None", "none")
  )
  
  names(raw_data) <- clean_column_names(names(raw_data))
  raw_data
}

prepare_seawater_full_metadata_table <- function(raw_data) {
  # Create a standardized table retaining analytical, geographic, temporal,
  # quality-control, and provenance fields.
  if (!requireNamespace("dplyr", quietly = TRUE)) {
    stop(
      "Package 'dplyr' is required. Install it with install.packages('dplyr').",
      call. = FALSE
    )
  }
  
  names(raw_data) <- clean_column_names(names(raw_data))
  
  d18o_column <- find_matching_column(raw_data, c("^d18O value", "^d18o value", "delta.*18.*o.*value", "delta.*18.*o"), TRUE, "seawater d18O column")
  salinity_column <- find_matching_column(raw_data, c("^Salinity value$", "^salinity value$", "salinity.*value", "^salinity$"), TRUE, "salinity column")
  sample_id_column <- find_matching_column(raw_data, c("^CoralHydro2k ID$", "^Sample ID$", "^Dataset ID$", "coralhydro2k.*id", "sample.*id", "dataset.*id"), FALSE, "sample identifier column")
  site_column <- find_matching_column(raw_data, c("^Site name or geographic area", "site.*name", "geographic.*area", "location.*description"), FALSE, "site or location column")
  location_type_column <- find_matching_column(raw_data, c("^Location type$", "location.*type"), FALSE, "location type column")
  location_description_column <- find_matching_column(raw_data, c("^Location description$", "location.*description"), FALSE, "location description column")
  year_column <- find_matching_column(raw_data, c("^Collection year$", "collection.*year", "^year$", "year.*common.*era"), FALSE, "collection year column")
  month_column <- find_matching_column(raw_data, c("^Collection month$", "collection.*month", "^month$"), FALSE, "collection month column")
  day_column <- find_matching_column(raw_data, c("^Collection day$", "collection.*day", "^day$"), FALSE, "collection day column")
  latitude_column <- find_matching_column(raw_data, c("^Latitude \\(decimal degrees N\\)$", "^latitude$", "geo.*lat", "lat"), FALSE, "latitude column")
  longitude_column <- find_matching_column(raw_data, c("^Longitude \\(decimal degrees E\\)$", "^longitude$", "geo.*lon", "lon"), FALSE, "longitude column")
  depth_column <- find_matching_column(raw_data, c("^Depth \\(meters below sea level\\)$", "^depth$", "depth.*meter"), FALSE, "depth column")
  depth_notes_column <- find_matching_column(raw_data, c("^Depth notes$", "depth.*notes"), FALSE, "depth notes column")
  d18o_error_column <- find_matching_column(raw_data, c("^d18O error", "d18o.*error"), FALSE, "d18O error column")
  d18o_correction_flag_column <- find_matching_column(raw_data, c("^d18O correction flag$", "d18o.*correction.*flag"), FALSE, "d18O correction flag column")
  d18o_correction_value_column <- find_matching_column(raw_data, c("^d18O correction value", "d18o.*correction.*value"), FALSE, "d18O correction value column")
  d18o_correction_notes_column <- find_matching_column(raw_data, c("^d18O correction notes$", "d18o.*correction.*notes"), FALSE, "d18O correction notes column")
  evaporation_flag_column <- find_matching_column(raw_data, c("^Evaporation flag$", "evaporation.*flag"), FALSE, "evaporation flag column")
  d2h_column <- find_matching_column(raw_data, c("^d2H value", "d2h.*value", "delta.*2h.*value"), FALSE, "d2H column")
  d2h_error_column <- find_matching_column(raw_data, c("^d2H error", "d2h.*error"), FALSE, "d2H error column")
  temperature_column <- find_matching_column(raw_data, c("^Temperature value", "temperature.*value"), FALSE, "temperature column")
  temperature_error_column <- find_matching_column(raw_data, c("^Temperature error", "temperature.*error"), FALSE, "temperature error column")
  salinity_units_column <- find_matching_column(raw_data, c("^Salinity units$", "salinity.*units"), FALSE, "salinity units column")
  salinity_error_column <- find_matching_column(raw_data, c("^Salinity error$", "salinity.*error"), FALSE, "salinity error column")
  temperature_salinity_notes_column <- find_matching_column(raw_data, c("^Temperature/salinity notes$", "temperature.*salinity.*notes"), FALSE, "temperature and salinity notes column")
  publication_citation_column <- find_matching_column(raw_data, c("^Publication citation$", "publication.*citation"), FALSE, "publication citation column")
  publication_doi_or_url_column <- find_matching_column(raw_data, c("^Publication DOI or URL$", "publication.*doi", "publication.*url"), FALSE, "publication DOI or URL column")
  dataset_citation_column <- find_matching_column(raw_data, c("^Dataset citation$", "dataset.*citation"), FALSE, "dataset citation column")
  dataset_url_column <- find_matching_column(raw_data, c("^Dataset URL$", "dataset.*url"), FALSE, "dataset URL column")
  dataset_id_column <- find_matching_column(raw_data, c("^Dataset ID$", "dataset.*id"), FALSE, "dataset ID column")
  access_date_column <- find_matching_column(raw_data, c("^Access date$", "access.*date"), FALSE, "access date column")
  provenance_notes_column <- find_matching_column(raw_data, c("^Data provenance notes$", "provenance.*notes"), FALSE, "data provenance notes column")
  
  standardized_data <- data.frame(
    coralhydro2k_id = extract_optional_character(raw_data, sample_id_column),
    sample_id = extract_optional_character(raw_data, sample_id_column),
    site_name = extract_optional_character(raw_data, site_column),
    location_type = extract_optional_character(raw_data, location_type_column),
    location_description = extract_optional_character(raw_data, location_description_column),
    collection_year = extract_optional_integer(raw_data, year_column),
    collection_month = extract_optional_integer(raw_data, month_column),
    collection_day = extract_optional_integer(raw_data, day_column),
    latitude = extract_optional_numeric(raw_data, latitude_column),
    longitude = extract_optional_numeric(raw_data, longitude_column),
    depth_m = extract_optional_numeric(raw_data, depth_column),
    depth_notes = extract_optional_character(raw_data, depth_notes_column),
    d18o_permil = suppressWarnings(as.numeric(clean_text_value(raw_data[[d18o_column]]))),
    d18o_error_permil = extract_optional_numeric(raw_data, d18o_error_column),
    d18o_correction_flag = extract_optional_character(raw_data, d18o_correction_flag_column),
    d18o_correction_value_permil = extract_optional_numeric(raw_data, d18o_correction_value_column),
    d18o_correction_notes = extract_optional_character(raw_data, d18o_correction_notes_column),
    evaporation_flag = extract_optional_character(raw_data, evaporation_flag_column),
    d2h_permil = extract_optional_numeric(raw_data, d2h_column),
    d2h_error_permil = extract_optional_numeric(raw_data, d2h_error_column),
    temperature_deg_c = extract_optional_numeric(raw_data, temperature_column),
    temperature_error_deg_c = extract_optional_numeric(raw_data, temperature_error_column),
    salinity = suppressWarnings(as.numeric(clean_text_value(raw_data[[salinity_column]]))),
    salinity_units = extract_optional_character(raw_data, salinity_units_column),
    salinity_error = extract_optional_numeric(raw_data, salinity_error_column),
    temperature_salinity_notes = extract_optional_character(raw_data, temperature_salinity_notes_column),
    publication_citation = extract_optional_character(raw_data, publication_citation_column),
    publication_doi_or_url = extract_optional_character(raw_data, publication_doi_or_url_column),
    dataset_citation = extract_optional_character(raw_data, dataset_citation_column),
    dataset_url = extract_optional_character(raw_data, dataset_url_column),
    dataset_id = extract_optional_character(raw_data, dataset_id_column),
    source_access_date = extract_optional_character(raw_data, access_date_column),
    data_provenance_notes = extract_optional_character(raw_data, provenance_notes_column),
    stringsAsFactors = FALSE
  )
  
  dplyr::as_tibble(standardized_data) |>
    dplyr::mutate(
      salinity_units_clean = toupper(trimws(salinity_units)),
      salinity_units_clean = dplyr::case_when(
        is.na(salinity_units_clean) ~ NA_character_,
        salinity_units_clean %in% c("PSU", "PSS-78", "PSS78", "PRACTICAL SALINITY", "PRACTICAL SALINITY UNIT") ~ "practical_salinity",
        TRUE ~ salinity_units_clean
      ),
      d18o_correction_flag_clean = toupper(trimws(d18o_correction_flag)),
      evaporation_flag_clean = toupper(trimws(evaporation_flag)),
      has_standard_salinity_units = salinity_units_clean == "practical_salinity",
      has_evaporation_flag = !is.na(evaporation_flag_clean) & evaporation_flag_clean != "N",
      has_d18o_correction_flag = !is.na(d18o_correction_flag_clean) & d18o_correction_flag_clean != "N",
      is_surface_5m = !is.na(depth_m) & depth_m <= 5,
      is_upper_50m = !is.na(depth_m) & depth_m <= 50,
      is_below_50m = !is.na(depth_m) & depth_m > 50,
      is_tropical_subtropical = !is.na(latitude) & latitude >= -35 & latitude <= 35,
      salinity_outside_broad_ocean_range = !is.na(salinity) & (salinity < 0 | salinity > 45),
      d18o_outside_broad_screening_range = !is.na(d18o_permil) & (d18o_permil < -15 | d18o_permil > 10),
      temperature_outside_broad_ocean_range = !is.na(temperature_deg_c) & (temperature_deg_c < -3 | temperature_deg_c > 45)
    )
}

add_depth_classes <- function(data) {
  if (!requireNamespace("dplyr", quietly = TRUE)) {
    stop("Package 'dplyr' is required.", call. = FALSE)
  }
  
  data |>
    dplyr::mutate(
      depth_class = dplyr::case_when(
        is.na(depth_m) ~ "missing depth",
        depth_m <= 5 ~ "surface, <=5 m",
        depth_m > 5 & depth_m <= 50 ~ "mixed layer, >5 to 50 m",
        depth_m > 50 ~ "subsurface, >50 m",
        TRUE ~ "unclassified"
      ),
      depth_class = factor(
        depth_class,
        levels = c(
          "surface, <=5 m",
          "mixed layer, >5 to 50 m",
          "subsurface, >50 m",
          "missing depth",
          "unclassified"
        )
      )
    )
}

prepare_seawater_d18o_salinity_data <- function(raw_data) {
  # Main processed table for paired d18O-salinity exploration.
  # Only records with both numeric d18O and numeric salinity are retained.
  prepare_seawater_full_metadata_table(raw_data) |>
    add_depth_classes() |>
    dplyr::filter(!is.na(d18o_permil), !is.na(salinity))
}

summarize_seawater_d18o_salinity_data <- function(clean_data) {
  if (!requireNamespace("dplyr", quietly = TRUE)) {
    stop(
      "Package 'dplyr' is required. Install it with install.packages('dplyr').",
      call. = FALSE
    )
  }
  
  dplyr::tibble(
    n_records_with_d18o_and_salinity = nrow(clean_data),
    n_unique_sites = dplyr::n_distinct(clean_data$site_name, na.rm = TRUE),
    n_unique_sample_ids = dplyr::n_distinct(clean_data$sample_id, na.rm = TRUE),
    earliest_collection_year = suppressWarnings(min(clean_data$collection_year, na.rm = TRUE)),
    latest_collection_year = suppressWarnings(max(clean_data$collection_year, na.rm = TRUE)),
    shallowest_depth_m = suppressWarnings(min(clean_data$depth_m, na.rm = TRUE)),
    deepest_depth_m = suppressWarnings(max(clean_data$depth_m, na.rm = TRUE)),
    n_surface_5m = sum(clean_data$is_surface_5m, na.rm = TRUE),
    n_upper_50m = sum(clean_data$is_upper_50m, na.rm = TRUE),
    n_below_50m = sum(clean_data$is_below_50m, na.rm = TRUE),
    n_tropical_subtropical = sum(clean_data$is_tropical_subtropical, na.rm = TRUE),
    n_salinity_unit_labels = dplyr::n_distinct(clean_data$salinity_units, na.rm = TRUE),
    n_nonstandard_or_missing_salinity_units = sum(!clean_data$has_standard_salinity_units | is.na(clean_data$has_standard_salinity_units), na.rm = TRUE),
    n_evaporation_flagged = sum(clean_data$has_evaporation_flag, na.rm = TRUE),
    n_d18o_correction_flagged = sum(clean_data$has_d18o_correction_flag, na.rm = TRUE),
    n_with_d2h = sum(!is.na(clean_data$d2h_permil)),
    n_with_temperature = sum(!is.na(clean_data$temperature_deg_c)),
    n_salinity_outside_broad_ocean_range = sum(clean_data$salinity_outside_broad_ocean_range, na.rm = TRUE),
    n_d18o_outside_broad_screening_range = sum(clean_data$d18o_outside_broad_screening_range, na.rm = TRUE),
    n_temperature_outside_broad_ocean_range = sum(clean_data$temperature_outside_broad_ocean_range, na.rm = TRUE),
    mean_d18o_permil = mean(clean_data$d18o_permil, na.rm = TRUE),
    mean_salinity = mean(clean_data$salinity, na.rm = TRUE),
    d18o_salinity_correlation = stats::cor(clean_data$d18o_permil, clean_data$salinity, use = "complete.obs")
  )
}
