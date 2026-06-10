# R/download.R
# ------------------------------------------------------------------------------
# NOAA/NCEI download helpers
#
# Project:
#   PAGES CoralHydro2k Seawater d18O and salinity workflow
#
# Purpose:
#   Provide transparent helper functions for downloading public NOAA/NCEI data
#   and metadata files while recording provenance.
#
# Design:
#   1. Existing files are not overwritten unless overwrite = TRUE.
#   2. Each download returns a manifest row with URL, destination path, status,
#      file size, and access date.
#   3. NOAA data-file links are discovered from NOAA metadata JSON whenever
#      possible, rather than manually copied from the web page.
# ------------------------------------------------------------------------------

download_source_file <- function(url, destination, overwrite = FALSE, quiet = TRUE) {
  if (!is.character(url) || length(url) != 1 || is.na(url) || !nzchar(url)) {
    stop("A valid single URL must be supplied.", call. = FALSE)
  }
  
  if (!is.character(destination) || length(destination) != 1 || is.na(destination) || !nzchar(destination)) {
    stop("A valid single destination file path must be supplied.", call. = FALSE)
  }
  
  dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
  
  if (file.exists(destination) && !overwrite) {
    return(data.frame(
      url = url,
      destination = destination,
      downloaded = FALSE,
      status = "exists_not_overwritten",
      file_size_bytes = file.info(destination)$size,
      access_date = as.character(Sys.Date()),
      stringsAsFactors = FALSE
    ))
  }
  
  download_status <- tryCatch(
    {
      utils::download.file(
        url = url,
        destfile = destination,
        mode = "wb",
        quiet = quiet
      )
      
      if (!file.exists(destination) || file.info(destination)$size == 0) {
        stop("Downloaded file is missing or empty.")
      }
      
      "downloaded"
    },
    error = function(e) {
      if (file.exists(destination) && file.info(destination)$size == 0) {
        unlink(destination)
      }
      
      paste0("failed: ", conditionMessage(e))
    }
  )
  
  data.frame(
    url = url,
    destination = destination,
    downloaded = identical(download_status, "downloaded"),
    status = download_status,
    file_size_bytes = if (file.exists(destination)) file.info(destination)$size else NA_real_,
    access_date = as.character(Sys.Date()),
    stringsAsFactors = FALSE
  )
}

read_noaa_metadata_json <- function(json_path) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop(
      "Package 'jsonlite' is required. Install it with install.packages('jsonlite').",
      call. = FALSE
    )
  }
  
  if (!file.exists(json_path)) {
    stop("NOAA metadata JSON does not exist at: ", json_path, call. = FALSE)
  }
  
  jsonlite::fromJSON(json_path, simplifyVector = FALSE)
}

extract_urls_from_metadata <- function(metadata_object) {
  urls <- character()
  
  search_nested_object <- function(x) {
    if (is.character(x)) {
      matches <- grep("^https?://", x, value = TRUE)
      urls <<- c(urls, matches)
    } else if (is.list(x)) {
      invisible(lapply(x, search_nested_object))
    }
    
    invisible(NULL)
  }
  
  search_nested_object(metadata_object)
  unique(urls)
}

identify_noaa_download_urls <- function(metadata_object) {
  if (!requireNamespace("dplyr", quietly = TRUE)) {
    stop(
      "Package 'dplyr' is required. Install it with install.packages('dplyr').",
      call. = FALSE
    )
  }
  
  all_urls <- extract_urls_from_metadata(metadata_object)
  
  downloadable_urls <- all_urls[
    grepl("\\.(csv|txt|tsv|xlsx?)(\\?|$)", all_urls, ignore.case = TRUE)
  ]
  
  downloadable_urls <- unique(downloadable_urls)
  
  if (length(downloadable_urls) == 0) {
    stop(
      "No CSV, TXT, TSV, or Excel download URLs were found in the NOAA metadata JSON. ",
      "Open the NOAA study page and confirm the available data-file links.",
      call. = FALSE
    )
  }
  
  data.frame(
    url = downloadable_urls,
    file_type = dplyr::case_when(
      grepl("\\.csv(\\?|$)", downloadable_urls, ignore.case = TRUE) ~ "csv_data",
      grepl("\\.tsv(\\?|$)", downloadable_urls, ignore.case = TRUE) ~ "tsv_data",
      grepl("\\.xlsx?(\\?|$)", downloadable_urls, ignore.case = TRUE) ~ "spreadsheet_data",
      grepl("\\.txt(\\?|$)", downloadable_urls, ignore.case = TRUE) ~ "text_or_template_metadata",
      TRUE ~ "unknown"
    ),
    stringsAsFactors = FALSE
  )
}
