# Notebook workflow order

All executable notebooks in this folder are R Markdown files. The workflow order is:

1. `00_setup.Rmd`, project setup, paths, package checks, and citation infrastructure.
2. `01_downloading_isotope_data.Rmd`, NOAA/NCEI acquisition and provenance for the Atwood et al. CoralHydro2k seawater δ18O and salinity database.
3. `02_processing_seawater_isotope_data.Rmd`, seawater δ18O/salinity structural cleaning, QA, maps, and exploratory figures.
4. `03_proxy_database_acquisition_inventory.Rmd`, Walter et al. CoralHydro2k proxy database acquisition, record-level inventory, Sr/Ca/δ18O classification, and initial ERSSTv5 match screening.
5. `04_record_level_calibration_screening.Rmd`, compatibility screen confirming record classes, seawater-support status, and the no-direct-δ18O-to-SST gate.
6. `05_srca_sst_calibration_workflow.Rmd`, Sr/Ca-ERSSTv5 matching and record-level OLS/WLS/optional Bayesian calibration outputs.
7. `06_coral_proxy_sst_calibration_summary.Rmd`, compact calibration-readiness summary for public review and quick checks.
8. `07_srca_sst_calibration_reconstruction.Rmd`, Sr/Ca-SST calibration exploration and reconstruction workflow.
9. `08_missing_observations_annual_sst_replica_figures.Rmd`, missing-observation accounting, seasonal QC, annual SST products, and diagnostics.

The main logical correction is that proxy database acquisition now precedes all screening and calibration notebooks. The previous `.ipynb` notebooks have been converted to `.Rmd` with Python chunks, so the existing Python helper module under `notebooks/lib/` remains available through reticulate-compatible R Markdown execution.
