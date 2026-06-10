"""CoralHydro2k proxy Sr/Ca-SST calibration workflow helpers.

This module implements the repository's canonical CoralHydro2k proxy workflow.
The scientific source is the Walter et al. 2022 NOAA/NCEI CoralHydro2k proxy
database described by Walter et al. 2023, not the newer seawater d18O product.
The seawater product remains useful support context, but it is not used as the
primary Sr/Ca proxy database.
"""

from __future__ import annotations

import argparse
import hashlib
import html
import math
import os
import pickle
import subprocess
import shutil
import tempfile
import urllib.request
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable, Mapping

import numpy as np
import pandas as pd


NOAA_PROXY_BASE_URL = "https://www.ncei.noaa.gov/pub/data/paleo/coral/coralhydro2k"
NOAA_PROXY_STUDY_ID = "35453"
NOAA_PROXY_DOI = "10.25921/yp94-v135"
NOAA_PROXY_VERSION = "1.0.0"
WALTER_ESSD_DOI = "10.5194/essd-15-2081-2023"
ERSSTv6_DATA_URL = (
    "https://downloads.psl.noaa.gov//Datasets/noaa.ersst.v6/sst.mnmean.nc"
)
ERSSTv6_SOURCE = "NOAA Extended Reconstructed Sea Surface Temperature V6"
DOWNLOAD_TIMEOUT_SECONDS = 60
CURL_MAX_TIME_SECONDS = 300
BAYESIAN_DIVERGENCE_THRESHOLD = 0
BAYESIAN_RHAT_MAX = 1.01
BAYESIAN_ESS_MIN = 400
BAYESIAN_SAMPLER_PROFILE = "hardened_standardized"
DEFAULT_BAYESIAN_DRAWS = 4000
DEFAULT_BAYESIAN_TUNE = 2000
DEFAULT_BAYESIAN_CHAINS = 4
DEFAULT_BAYESIAN_TARGET_ACCEPT = 0.95
DEFAULT_BAYESIAN_RANDOM_SEED = 20260609
DEFAULT_POSTERIOR_ENSEMBLE_MEMBERS = 100

PROXY_SOURCE_FILES: dict[str, dict[str, object]] = {
    "coralhydro2k-walter2022.txt": {
        "url": f"{NOAA_PROXY_BASE_URL}/coralhydro2k-walter2022.txt",
        "description": "NOAA text metadata and dataset summary",
        "required": True,
    },
    "CoralHydro2k_LiPD.zip": {
        "url": f"{NOAA_PROXY_BASE_URL}/CoralHydro2k_LiPD.zip",
        "description": "Canonical LiPD serialization",
        "required": True,
    },
    "CoralHydro2k_Python.pkl": {
        "url": f"{NOAA_PROXY_BASE_URL}/CoralHydro2k_Python.pkl",
        "description": "Official Python serialization used for inventory building",
        "required": True,
    },
    "CoralHydro2k_ExampleCode.zip": {
        "url": f"{NOAA_PROXY_BASE_URL}/CoralHydro2k_ExampleCode.zip",
        "description": "Official CoralHydro2k example code",
        "required": True,
    },
    "CoralHydro2k_R.RData": {
        "url": f"{NOAA_PROXY_BASE_URL}/CoralHydro2k_R.RData",
        "description": "Optional official R serialization",
        "required": False,
    },
    "CoralHydro2k_Matlab.mat": {
        "url": f"{NOAA_PROXY_BASE_URL}/CoralHydro2k_Matlab.mat",
        "description": "Optional official MATLAB serialization",
        "required": False,
    },
}

WALTER_EXPECTED_COUNTS = {
    "paired_srca_d18o": 54,
    "d18o_only": 79,
    "srca_only": 46,
    "unpaired_proxy": 125,
}

FREQUENTIST_CALIBRATION_COLUMNS = [
    "record_id",
    "model",
    "slope",
    "intercept",
    "slope_se",
    "intercept_se",
    "r_squared",
    "pearson_r",
    "negative_srca_sst_relationship",
    "n",
    "overlap_start_year",
    "overlap_end_year",
    "validation_scheme",
    "validation_block",
    "sst_source",
    "calibration_status",
]

BAYESIAN_CALIBRATION_COLUMNS = [
    "record_id",
    "record_class",
    "site_name",
    "species",
    "proxy_variable",
    "model",
    "slope_mean",
    "slope_sd",
    "intercept_mean",
    "intercept_sd",
    "sigma_mean",
    "rhat_max",
    "ess_bulk_min",
    "ess_tail_min",
    "divergences",
    "divergence_count",
    "posterior_predictive_sst_p025",
    "posterior_predictive_sst_median",
    "posterior_predictive_sst_p975",
    "n_obs",
    "n",
    "overlap_start",
    "overlap_end",
    "overlap_start_year",
    "overlap_end_year",
    "sst_mean",
    "sst_sd",
    "sampler_profile",
    "draws",
    "tune",
    "chains",
    "target_accept",
    "random_seed",
    "bayesian_status",
    "diagnostic_failure_reason",
    "use_for_reconstruction",
    "validation_scheme",
    "validation_block",
    "sst_source",
]

CALIBRATION_STATUS_COLUMNS = [
    "record_id",
    "record_class",
    "site_name",
    "species",
    "proxy_variable",
    "n_obs",
    "overlap_start",
    "overlap_end",
    "ols_slope",
    "ols_r2",
    "ols_status",
    "wls_status",
    "bayesian_status",
    "diagnostic_failure_reason",
    "reconstruction_screen_status",
    "reconstruction_failure_reason",
    "use_for_reconstruction",
    "notes",
]

RECONSTRUCTION_SUMMARY_COLUMNS = [
    "record_id",
    "record_class",
    "site_name",
    "species",
    "n_observations",
    "n_ensemble_members",
    "year_start",
    "year_end",
    "posterior_sst_mean",
    "posterior_sst_p025",
    "posterior_sst_p975",
    "status",
]

PUBLICATION_SUMMARY_COLUMNS = [
    "metric",
    "value",
    "status",
    "interpretation",
]


@dataclass(frozen=True)
class ProjectPaths:
    """Stable project paths for the CoralHydro2k proxy workflow."""

    project_root: Path
    proxy_raw_dir: Path
    proxy_metadata_dir: Path
    proxy_processed_dir: Path
    ERSSTv6_raw_dir: Path
    ERSSTv6_sst_nc: Path
    source_manifest_csv: Path
    proxy_inventory_csv: Path
    proxy_timeseries_long_csv: Path
    proxy_classification_csv: Path
    proxy_inventory_qa_csv: Path
    proxy_sst_match_csv: Path
    proxy_sst_match_qa_csv: Path
    proxy_calibration_dataset_csv: Path
    proxy_calibration_ols_csv: Path
    proxy_calibration_wls_csv: Path
    proxy_calibration_bayesian_csv: Path
    proxy_calibration_bayesian_screening_csv: Path
    proxy_calibration_ols_screening_csv: Path
    proxy_calibration_status_csv: Path
    proxy_posterior_sst_ensemble_nc: Path
    proxy_reconstruction_summary_csv: Path
    proxy_posterior_sst_examples_png: Path
    proxy_publication_summary_csv: Path
    proxy_publication_summary_png: Path
    proxy_publication_summary_pdf: Path
    proxy_final_report_html: Path
    proxy_publication_qa_csv: Path
    proxy_calibration_qa_csv: Path
    proxy_observation_drop_accounting_csv: Path
    seawater_support_screen_csv: Path
    legacy_current_source_screen_csv: Path
    legacy_current_source_qa_csv: Path
    legacy_coral_proxy_inventory_qa_csv: Path


def _resolve_project_path(project_root: Path, value: Path | str | None) -> Path | None:
    if value is None:
        return None
    path = Path(value)
    return path if path.is_absolute() else project_root / path


def get_project_paths(
    project_root: Path | str,
    proxy_raw_dir: Path | str | None = None,
    proxy_processed_dir: Path | str | None = None,
    qa_dir: Path | str | None = None,
    tables_dir: Path | str | None = None,
    sst_path: Path | str | None = None,
) -> ProjectPaths:
    root = Path(project_root).resolve()
    proxy_raw = _resolve_project_path(root, proxy_raw_dir) or root / "data" / "raw" / "coralhydro2k_proxy"
    proxy_processed = (
        _resolve_project_path(root, proxy_processed_dir)
        or root / "data" / "processed" / "coralhydro2k_proxy"
    )
    qa_output_dir = _resolve_project_path(root, qa_dir) or root / "outputs" / "logs" / "qa"
    table_output_dir = _resolve_project_path(root, tables_dir) or root / "outputs" / "tables"
    ERSSTv6_sst = (
        _resolve_project_path(root, sst_path)
        or root / "data" / "raw" / "ERSSTv6" / "sst.mnmean.nc"
    )
    return ProjectPaths(
        project_root=root,
        proxy_raw_dir=proxy_raw,
        proxy_metadata_dir=root / "data" / "metadata" / "coralhydro2k_proxy",
        proxy_processed_dir=proxy_processed,
        ERSSTv6_raw_dir=ERSSTv6_sst.parent,
        ERSSTv6_sst_nc=ERSSTv6_sst,
        source_manifest_csv=qa_output_dir / "coralhydro2k_proxy_source_manifest.csv",
        proxy_inventory_csv=proxy_processed / "coralhydro2k_proxy_record_inventory.csv",
        proxy_timeseries_long_csv=proxy_processed / "coralhydro2k_proxy_timeseries_long.csv",
        proxy_classification_csv=table_output_dir / "coralhydro2k_proxy_record_classification.csv",
        proxy_inventory_qa_csv=qa_output_dir / "coralhydro2k_proxy_inventory_qa.csv",
        proxy_sst_match_csv=proxy_processed / "coralhydro2k_proxy_sst_matches.csv",
        proxy_sst_match_qa_csv=qa_output_dir / "coralhydro2k_proxy_sst_match_qa.csv",
        proxy_calibration_dataset_csv=proxy_processed
        / "coralhydro2k_proxy_calibration_dataset.csv",
        proxy_calibration_ols_csv=table_output_dir
        / "coralhydro2k_proxy_ols_calibration.csv",
        proxy_calibration_wls_csv=table_output_dir
        / "coralhydro2k_proxy_wls_calibration.csv",
        proxy_calibration_bayesian_csv=table_output_dir
        / "coralhydro2k_proxy_bayesian_posterior_summary.csv",
        proxy_calibration_bayesian_screening_csv=table_output_dir
        / "coralhydro2k_proxy_bayesian_posterior_summary_screening.csv",
        proxy_calibration_ols_screening_csv=table_output_dir
        / "coralhydro2k_proxy_ols_calibration_screening.csv",
        proxy_calibration_status_csv=table_output_dir
        / "coralhydro2k_proxy_calibration_status.csv",
        proxy_posterior_sst_ensemble_nc=proxy_processed
        / "coralhydro2k_proxy_posterior_sst_ensemble.nc",
        proxy_reconstruction_summary_csv=table_output_dir
        / "coralhydro2k_proxy_reconstruction_summary.csv",
        proxy_posterior_sst_examples_png=root
        / "outputs"
        / "figures"
        / "coralhydro2k_proxy_posterior_sst_examples.png",
        proxy_publication_summary_csv=table_output_dir
        / "coralhydro2k_proxy_publication_summary.csv",
        proxy_publication_summary_png=root
        / "outputs"
        / "figures"
        / "coralhydro2k_proxy_publication_summary.png",
        proxy_publication_summary_pdf=root
        / "outputs"
        / "figures"
        / "coralhydro2k_proxy_publication_summary.pdf",
        proxy_final_report_html=root
        / "outputs"
        / "reports"
        / "coralhydro2k_proxy_srca_sst_screening_report.html",
        proxy_publication_qa_csv=qa_output_dir
        / "coralhydro2k_proxy_publication_outputs_qa.csv",
        proxy_calibration_qa_csv=qa_output_dir / "coralhydro2k_proxy_calibration_qa.csv",
        proxy_observation_drop_accounting_csv=qa_output_dir
        / "coralhydro2k_proxy_observation_drop_accounting.csv",
        seawater_support_screen_csv=root
        / "outputs"
        / "tables"
        / "coralhydro2k_seawater_support_calibration_screen.csv",
        legacy_current_source_screen_csv=root
        / "outputs"
        / "tables"
        / "coralhydro2k_current_source_calibration_screen.csv",
        legacy_current_source_qa_csv=root
        / "outputs"
        / "logs"
        / "qa"
        / "coralhydro2k_current_source_calibration_qa.csv",
        legacy_coral_proxy_inventory_qa_csv=root
        / "outputs"
        / "logs"
        / "qa"
        / "coralhydro2k_coral_proxy_inventory_calibration_qa.csv",
    )


def ensure_report_output_directories(project_root: Path | str) -> dict[str, Path]:
    """Create canonical project-root output directories.

    This prevents notebooks rendered from ``notebooks/`` from accidentally
    writing reports, figures, tables, or QA files under ``notebooks/outputs``.
    """

    root = Path(project_root).resolve()
    directories = {
        "reports": root / "outputs" / "reports",
        "figures": root / "outputs" / "figures",
        "tables": root / "outputs" / "tables",
        "qa": root / "outputs" / "logs" / "qa",
    }
    for directory in directories.values():
        directory.mkdir(parents=True, exist_ok=True)
    return directories


def ensure_workflow_directories(paths: ProjectPaths) -> None:
    ensure_report_output_directories(paths.project_root)

    for directory in [
        paths.proxy_raw_dir,
        paths.proxy_metadata_dir,
        paths.proxy_processed_dir,
        paths.ERSSTv6_raw_dir,
        paths.source_manifest_csv.parent,
        paths.proxy_classification_csv.parent,
        paths.proxy_calibration_dataset_csv.parent,
        paths.proxy_inventory_qa_csv.parent,
        paths.proxy_posterior_sst_examples_png.parent,
        paths.proxy_final_report_html.parent,
    ]:
        directory.mkdir(parents=True, exist_ok=True)


def _utc_access_date() -> str:
    return datetime.now(timezone.utc).date().isoformat()


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def print_table_for_rmarkdown(
    table: pd.DataFrame,
    title: str | None = None,
    max_rows: int | None = 20,
) -> None:
    """Print a DataFrame safely during reticulate/R Markdown rendering.

    Jupyter's ``display`` function is not available during normal
    ``rmarkdown::render()`` execution. This helper gives readable text output
    without requiring IPython.
    """

    if title:
        print(title)

    if table is None:
        print("(table is None)")
        return

    if table.empty:
        print("(empty table)")
        return

    view = table.head(max_rows) if max_rows is not None else table
    print(view.to_string(index=False))


def check_python_dependencies(include_bayesian: bool = False) -> pd.DataFrame:
    """Check Python package availability for the proxy workflow."""

    required = ["numpy", "pandas", "xarray"]
    optional = ["statsmodels", "matplotlib"]
    bayesian = ["pymc", "arviz"] if include_bayesian else []

    rows: list[dict[str, object]] = []
    for package in required + optional + bayesian:
        try:
            module = __import__(package)
            version = getattr(module, "__version__", "")
            available = True
        except ModuleNotFoundError:
            version = ""
            available = False

        rows.append(
            {
                "package": package,
                "required_for": "bayesian_calibration"
                if package in bayesian
                else "core_workflow"
                if package in required
                else "optional_enhancement",
                "available": available,
                "version": version,
                "status": "pass"
                if available or package in optional
                else "missing_required",
            }
        )

    return pd.DataFrame(rows)


def download_source_files(
    destination_dir: Path | str, sources: Mapping[str, Mapping[str, object]]
) -> pd.DataFrame:
    """Download source files if absent and preserve existing raw files."""

    destination = Path(destination_dir)
    destination.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, object]] = []
    access_date = _utc_access_date()

    for file_name, source in sources.items():
        output_path = destination / file_name
        source_url = str(source["url"])
        required = bool(source.get("required", True))
        status = "exists_preserved"

        if not output_path.exists():
            status = "downloaded"
            tmp_path = _download_to_temp_file(source_url, destination, file_name)
            tmp_path.replace(output_path)

        rows.append(
            {
                "file_name": file_name,
                "description": str(source.get("description", "")),
                "source_url": source_url,
                "required": required,
                "download_status": status,
                "local_path": str(output_path),
                "bytes": output_path.stat().st_size if output_path.exists() else 0,
                "sha256": file_sha256(output_path) if output_path.exists() else "",
                "access_date": access_date,
                "source_organization": "NOAA National Centers for Environmental Information",
                "source_title": "NOAA/WDS Paleoclimatology - CoralHydro2k Database",
                "source_doi": NOAA_PROXY_DOI,
                "source_version": NOAA_PROXY_VERSION,
                "noaa_study_id": NOAA_PROXY_STUDY_ID,
            }
        )

    return pd.DataFrame(rows)


def _download_to_temp_file(source_url: str, destination: Path, file_name: str) -> Path:
    with tempfile.NamedTemporaryFile(
        delete=False, dir=destination, prefix=f".{file_name}.", suffix=".tmp"
    ) as tmp:
        tmp_path = Path(tmp.name)

    try:
        if source_url.startswith("file://"):
            with urllib.request.urlopen(
                source_url, timeout=DOWNLOAD_TIMEOUT_SECONDS
            ) as response:
                with tmp_path.open("wb") as handle:
                    shutil.copyfileobj(response, handle)
        elif shutil.which("curl"):
            subprocess.run(
                [
                    "curl",
                    "-L",
                    "--fail",
                    "--connect-timeout",
                    str(DOWNLOAD_TIMEOUT_SECONDS),
                    "--max-time",
                    str(CURL_MAX_TIME_SECONDS),
                    "-o",
                    str(tmp_path),
                    source_url,
                ],
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
        else:
            with urllib.request.urlopen(
                source_url, timeout=DOWNLOAD_TIMEOUT_SECONDS
            ) as response:
                with tmp_path.open("wb") as handle:
                    shutil.copyfileobj(response, handle)
    except Exception:
        if tmp_path.exists():
            tmp_path.unlink()
        raise

    return tmp_path


def download_proxy_source_files(
    paths: ProjectPaths, include_optional_serializations: bool = False
) -> pd.DataFrame:
    sources = {
        name: metadata
        for name, metadata in PROXY_SOURCE_FILES.items()
        if include_optional_serializations or bool(metadata["required"])
    }
    return download_source_files(paths.proxy_raw_dir, sources)


def download_ERSSTv6_file(
    destination_path: Path | str,
    source_url: str = ERSSTv6_DATA_URL,
) -> pd.DataFrame:
    """Download ERSSTv6 monthly SST NetCDF if absent and preserve raw files."""

    output_path = Path(destination_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    access_date = _utc_access_date()
    status = "exists_preserved"

    if not output_path.exists():
        status = "downloaded"
        tmp_path = _download_to_temp_file(source_url, output_path.parent, output_path.name)
        tmp_path.replace(output_path)

    return pd.DataFrame(
        [
            {
                "file_name": output_path.name,
                "description": "NOAA ERSSTv6 monthly SST NetCDF",
                "source_url": source_url,
                "required": True,
                "download_status": status,
                "local_path": str(output_path),
                "bytes": output_path.stat().st_size if output_path.exists() else 0,
                "sha256": file_sha256(output_path) if output_path.exists() else "",
                "access_date": access_date,
                "source_organization": "NOAA Physical Sciences Laboratory",
                "source_title": "NOAA Extended Reconstructed Sea Surface Temperature V5",
                "source_doi": "10.1175/JCLI-D-16-0836.1",
                "source_version": "ERSSTv6",
                "noaa_study_id": "",
            }
        ]
    )


def download_ERSSTv6_source_file(paths: ProjectPaths) -> pd.DataFrame:
    return download_ERSSTv6_file(paths.ERSSTv6_sst_nc)


def _is_missing(value: object) -> bool:
    if value is None:
        return True
    try:
        return bool(pd.isna(value))
    except (TypeError, ValueError):
        return False


def _first_present(record: Mapping[str, object], columns: Iterable[str]) -> object:
    for column in columns:
        if column in record and not _is_missing(record[column]):
            return record[column]
    return ""


def _to_list(value: object) -> list[object]:
    if value is None:
        return []
    if isinstance(value, list):
        return value
    if isinstance(value, tuple):
        return list(value)
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, pd.Series):
        return value.tolist()
    if isinstance(value, str):
        return [value]
    if _is_missing(value):
        return []
    return [value]


def _as_bool(value: object) -> bool:
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if value is None or _is_missing(value):
        return False
    if isinstance(value, (int, float, np.integer, np.floating)):
        return bool(value)
    return str(value).strip().lower() in {"true", "t", "yes", "y", "1"}


def _as_float(value: object, default: float = np.nan) -> float:
    if value is None or _is_missing(value):
        return default
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def normalize_proxy_variable_name(variable_name: object) -> str:
    """Map common CoralHydro2k spellings to stable proxy classes."""

    text = str(variable_name).strip().lower()
    compact = (
        text.replace(" ", "")
        .replace("_", "")
        .replace("-", "")
        .replace("/", "")
        .replace("delta", "d")
        .replace("oxygen", "o")
    )
    compact = compact.replace("18o", "18o").replace("18O", "18o")
    if "sr" in compact and "ca" in compact:
        return "srca"
    if "d18o" in compact or "18o" in compact or "delta18" in compact:
        return "d18o"
    if "d18osw" in compact or "swd18o" in compact:
        return "d18osw"
    return text or "unknown"


def srca_series_role(variable_name: object) -> str:
    """Classify a Sr/Ca-class series as primary, uncertainty, or annual.

    The CoralHydro2k compilation stores derivative Sr/Ca series alongside the
    primary monthly measurement, e.g. ``SrCaUncertainty`` (the measurement
    standard error) and ``SrCa_annual`` (annual means). These must never be
    treated as Sr/Ca proxy values in calibration. Only the primary series is a
    proxy value; the uncertainty series is an error column; the annual series is
    routed to the separate annual workflow.
    """

    text = str(variable_name).strip().lower()
    compact = (
        text.replace(" ", "").replace("_", "").replace("-", "").replace("/", "")
    )
    if (
        "uncertainty" in compact
        or "stderr" in compact
        or "standarderror" in compact
        or compact.endswith("error")
    ):
        return "uncertainty"
    if "annual" in compact:
        return "annual"
    return "primary"


def _record_proxy_flags(record: Mapping[str, object]) -> tuple[bool, bool]:
    variables = _to_list(record.get("variables"))
    if not variables:
        variables = _to_list(record.get("proxy_type"))
    if not variables:
        variables = _to_list(record.get("paleoData_variableName"))
    normalized = {normalize_proxy_variable_name(value) for value in variables}
    has_srca = _as_bool(record.get("has_srca")) or "srca" in normalized
    has_coral_d18o = _as_bool(record.get("has_coral_d18o")) or "d18o" in normalized
    return has_srca, has_coral_d18o


def classify_proxy_record(record: Mapping[str, object]) -> dict[str, object]:
    """Classify a CoralHydro2k proxy record by calibration use."""

    has_srca, has_coral_d18o = _record_proxy_flags(record)
    record_id = str(record.get("record_id", "")).strip() or "unidentified_record"
    latitude = _as_float(
        _first_present(record, ["geo_latitude", "latitude", "geo_meanLat"])
    )
    longitude = _as_float(
        _first_present(record, ["geo_longitude", "longitude", "geo_meanLon"])
    )
    min_year = _as_float(record.get("min_year"))
    max_year = _as_float(record.get("max_year"))
    has_coordinates = np.isfinite(latitude) and np.isfinite(longitude)
    has_time_span = np.isfinite(min_year) and np.isfinite(max_year)

    blocked_reasons = []
    if not has_coordinates:
        blocked_reasons.append("missing validated coordinates")
    if not has_time_span:
        blocked_reasons.append("missing validated chronology")

    if has_srca and has_coral_d18o:
        record_class = "paired_srca_d18o"
        required_next_step = (
            "Use Sr/Ca for SST calibration and reserve coral d18O for paired "
            "hydrologic or proxy-system interpretation."
        )
    elif has_srca:
        record_class = "srca_only"
        required_next_step = (
            "Match record to ERSSTv6 or a verified instrumental SST product and "
            "run Sr/Ca-SST calibration diagnostics."
        )
    elif has_coral_d18o:
        record_class = "d18o_only"
        required_next_step = (
            "Do not run direct SST calibration: coral d18O is not a pure SST "
            "proxy without paired Sr/Ca, d18Osw, salinity, or model constraints."
        )
    else:
        record_class = "other_blocked"
        blocked_reasons.append("no coral Sr/Ca or coral d18O proxy identified")
        required_next_step = (
            "Review source metadata before including this record in proxy "
            "calibration or proxy-system modeling."
        )

    return {
        "record_id": record_id,
        "record_class": record_class,
        "has_srca": has_srca,
        "has_coral_d18o": has_coral_d18o,
        "direct_srca_sst_candidate": bool(has_srca and has_coordinates and has_time_span),
        "d18o_direct_sst_candidate": False,
        "required_next_step": required_next_step,
        "blocked_reason": "; ".join(blocked_reasons),
    }


def _load_pickle_container(pickle_path: Path) -> object:
    with pickle_path.open("rb") as handle:
        return pickle.load(handle)


def _coerce_timeseries_table(container: object) -> pd.DataFrame:
    if isinstance(container, pd.DataFrame):
        return container.copy()
    if isinstance(container, Mapping):
        for key in ["TS", "sTS", "timeseries", "timeSeries"]:
            if key in container:
                return _coerce_timeseries_table(container[key])
        return pd.DataFrame(container)
    if isinstance(container, list):
        return pd.DataFrame(container)
    raise TypeError(
        "Unsupported CoralHydro2k Python serialization structure. Expected a "
        "DataFrame, dict with TS/sTS, or list-like table."
    )


def load_proxy_timeseries_table(pickle_path: Path | str) -> pd.DataFrame:
    """Load the official CoralHydro2k Python serialization into a flat table."""

    container = _load_pickle_container(Path(pickle_path))
    table = _coerce_timeseries_table(container)
    if table.empty:
        raise ValueError("CoralHydro2k Python serialization produced an empty table.")
    return table


def _record_id_from_row(row: Mapping[str, object]) -> str:
    value = _first_present(
        row,
        [
            "paleoData_ch2kCoreCode",
            "ch2kCoreCode",
            "coreCode",
            "dataSetName",
            "paleoData_dataSetName",
        ],
    )
    return str(value).strip() or "unidentified_record"


def _variable_from_row(row: Mapping[str, object]) -> str:
    value = _first_present(
        row,
        [
            "paleoData_variableName",
            "variableName",
            "paleoData_proxy",
            "paleoData_proxyGeneral",
        ],
    )
    return str(value).strip() or "unknown"


def _numeric_years_from_row(row: Mapping[str, object]) -> list[float]:
    values = _to_list(
        _first_present(
            row,
            [
                "time_values",
                "year",
                "years",
                "time",
                "paleoData_year",
                "paleoData_time",
            ],
        )
    )
    years = pd.to_numeric(pd.Series(values), errors="coerce").dropna()
    return years.astype(float).tolist()


def _proxy_values_from_row(row: Mapping[str, object]) -> list[float]:
    values = _to_list(
        _first_present(
            row,
            [
                "paleoData_values",
                "values",
                "proxy_values",
                "paleoData_value",
            ],
        )
    )
    numeric = pd.to_numeric(pd.Series(values), errors="coerce")
    return numeric.astype(float).where(pd.notna(numeric), np.nan).tolist()


def build_proxy_record_inventory(timeseries_table: pd.DataFrame) -> pd.DataFrame:
    """Build one row per CoralHydro2k coral record/core."""

    rows: list[dict[str, object]] = []
    table = timeseries_table.copy()
    table["_record_id"] = table.apply(lambda row: _record_id_from_row(row), axis=1)
    table["_variable_name"] = table.apply(lambda row: _variable_from_row(row), axis=1)
    table["_proxy_class"] = table["_variable_name"].map(normalize_proxy_variable_name)

    for record_id, group in table.groupby("_record_id", dropna=False):
        first = group.iloc[0].to_dict()
        years: list[float] = []
        for _, row in group.iterrows():
            years.extend(_numeric_years_from_row(row.to_dict()))
        finite_years = [year for year in years if np.isfinite(year)]
        variable_names = sorted({str(value) for value in group["_variable_name"].tolist()})
        proxy_classes = sorted({str(value) for value in group["_proxy_class"].tolist()})
        has_srca = "srca" in proxy_classes
        has_coral_d18o = "d18o" in proxy_classes

        record = {
            "record_id": str(record_id),
            "dataSetName": str(_first_present(first, ["dataSetName", "datasetName"])),
            "variables": "; ".join(variable_names),
            "proxy_classes": "; ".join(proxy_classes),
            "has_srca": has_srca,
            "has_coral_d18o": has_coral_d18o,
            "geo_latitude": _as_float(
                _first_present(first, ["geo_latitude", "geo_meanLat", "latitude"])
            ),
            "geo_longitude": _as_float(
                _first_present(first, ["geo_longitude", "geo_meanLon", "longitude"])
            ),
            "geo_siteName": str(_first_present(first, ["geo_siteName", "siteName"])),
            "geo_ocean": str(_first_present(first, ["geo_ocean", "ocean"])),
            "paleoData_archiveSpecies": str(
                _first_present(
                    first,
                    [
                        "paleoData_archiveSpecies",
                        "archiveSpecies",
                        "paleoData_species",
                    ],
                )
            ),
            "paleoData_coralHydro2kGroup": str(
                _first_present(
                    first,
                    [
                        "paleoData_coralHydro2kGroup",
                        "coralHydro2kGroup",
                        "coreGroup",
                    ],
                )
            ),
            "hasResolution_nominal": str(
                _first_present(first, ["hasResolution_nominal", "resolution"])
            ),
            "min_year": min(finite_years) if finite_years else np.nan,
            "max_year": max(finite_years) if finite_years else np.nan,
            "n_time_series": int(len(group)),
            "n_srca_time_series": int((group["_proxy_class"] == "srca").sum()),
            "n_d18o_time_series": int((group["_proxy_class"] == "d18o").sum()),
            "publication_doi": str(
                _first_present(first, ["pub1_doi", "pub1_DOI", "publication_doi"])
            ),
            "publication_citation": str(
                _first_present(
                    first,
                    ["pub1_citation", "pub1_author", "publication_citation"],
                )
            ),
            "original_data_url": str(
                _first_present(
                    first,
                    ["paleoData_originalDataUrl", "originalDataUrl", "dataUrl"],
                )
            ),
        }
        record.update(classify_proxy_record(record))
        rows.append(record)

    return pd.DataFrame(rows).sort_values("record_id").reset_index(drop=True)


def build_proxy_timeseries_long(timeseries_table: pd.DataFrame) -> pd.DataFrame:
    """Explode Sr/Ca and d18O proxy time series to observation-level rows."""

    rows: list[dict[str, object]] = []
    for row_index, row in timeseries_table.reset_index(drop=True).iterrows():
        raw = row.to_dict()
        record_id = _record_id_from_row(raw)
        variable_name = _variable_from_row(raw)
        proxy_class = normalize_proxy_variable_name(variable_name)
        if proxy_class not in {"srca", "d18o", "d18osw"}:
            continue

        years = _numeric_years_from_row(raw)
        values = _proxy_values_from_row(raw)
        if not years or not values:
            continue
        n = min(len(years), len(values))
        for year, value in zip(years[:n], values[:n]):
            if not np.isfinite(year) or not np.isfinite(value):
                continue
            rows.append(
                {
                    "record_id": record_id,
                    "time_series_row": int(row_index),
                    "proxy_variable_name": variable_name,
                    "proxy_class": proxy_class,
                    "proxy_units": str(
                        _first_present(raw, ["paleoData_units", "units"])
                    ),
                    "year": float(year),
                    "proxy_value": float(value),
                    "geo_latitude": _as_float(
                        _first_present(raw, ["geo_latitude", "geo_meanLat", "latitude"])
                    ),
                    "geo_longitude": _as_float(
                        _first_present(
                            raw, ["geo_longitude", "geo_meanLon", "longitude"]
                        )
                    ),
                    "paleoData_archiveSpecies": str(
                        _first_present(raw, ["paleoData_archiveSpecies", "archiveSpecies"])
                    ),
                }
            )
    return pd.DataFrame(rows)


def build_proxy_inventory_qa(inventory: pd.DataFrame) -> pd.DataFrame:
    """Compare record classes with Walter et al. expected source counts."""

    counts = inventory["record_class"].value_counts().to_dict()
    paired = int(counts.get("paired_srca_d18o", 0))
    d18o_only = int(counts.get("d18o_only", 0))
    srca_only = int(counts.get("srca_only", 0))
    unpaired = d18o_only + srca_only
    rows = [
        {
            "check": "paired_srca_d18o_count",
            "status": "pass"
            if paired == WALTER_EXPECTED_COUNTS["paired_srca_d18o"]
            else "review",
            "expected": WALTER_EXPECTED_COUNTS["paired_srca_d18o"],
            "observed": paired,
            "detail": "Walter et al. report 54 paired Sr/Ca-d18O records.",
        },
        {
            "check": "unpaired_proxy_count",
            "status": "pass"
            if unpaired == WALTER_EXPECTED_COUNTS["unpaired_proxy"]
            else "review",
            "expected": WALTER_EXPECTED_COUNTS["unpaired_proxy"],
            "observed": unpaired,
            "detail": "Walter et al. report 125 unpaired Sr/Ca or d18O records.",
        },
        {
            "check": "srca_only_count",
            "status": "pass"
            if srca_only == WALTER_EXPECTED_COUNTS["srca_only"]
            else "review",
            "expected": WALTER_EXPECTED_COUNTS["srca_only"],
            "observed": srca_only,
            "detail": "Expected count is derived from 125 unpaired records minus 79 d18O-only records.",
        },
        {
            "check": "d18o_only_count",
            "status": "pass"
            if d18o_only == WALTER_EXPECTED_COUNTS["d18o_only"]
            else "review",
            "expected": WALTER_EXPECTED_COUNTS["d18o_only"],
            "observed": d18o_only,
            "detail": "Expected count is the Walter et al. d18O-only unpaired count.",
        },
        {
            "check": "d18o_direct_sst_gate",
            "status": "pass"
            if not inventory.get("d18o_direct_sst_candidate", pd.Series([False])).any()
            else "fail",
            "expected": 0,
            "observed": int(
                inventory.get("d18o_direct_sst_candidate", pd.Series([False])).sum()
            ),
            "detail": "Coral d18O-only records must not be flagged for direct SST calibration.",
        },
    ]
    return pd.DataFrame(rows)


def nearest_ERSSTv6_grid_point(latitude: float, longitude: float) -> dict[str, float]:
    """Return the nearest NOAA ERSSTv6 2-degree grid point."""

    lat_grid = np.arange(-88.0, 90.0, 2.0)
    lon_grid = np.arange(0.0, 360.0, 2.0)
    lon_0360 = float(longitude) % 360.0
    nearest_lat = float(lat_grid[np.argmin(np.abs(lat_grid - float(latitude)))])
    nearest_lon = float(lon_grid[np.argmin(np.abs(lon_grid - lon_0360))])
    return {
        "input_latitude": float(latitude),
        "input_longitude": float(longitude),
        "input_longitude_0_360": round(lon_0360, 6),
        "ERSSTv6_latitude": nearest_lat,
        "ERSSTv6_longitude": nearest_lon,
    }


def build_ERSSTv6_match_table(
    inventory: pd.DataFrame, ERSSTv6_file: Path | str | None = None
) -> pd.DataFrame:
    """Prepare record-level ERSSTv6 nearest-grid and overlap metadata."""

    rows: list[dict[str, object]] = []
    ersst_path = Path(ERSSTv6_file) if ERSSTv6_file else None
    has_ersst = bool(ersst_path and ersst_path.exists())

    for record in inventory.to_dict("records"):
        if not bool(record.get("direct_srca_sst_candidate", False)):
            continue
        latitude = _as_float(record.get("geo_latitude"))
        longitude = _as_float(record.get("geo_longitude"))
        min_year = _as_float(record.get("min_year"))
        max_year = _as_float(record.get("max_year"))
        grid = nearest_ERSSTv6_grid_point(latitude, longitude)
        overlap_start = max(min_year, 1950.0) if np.isfinite(min_year) else np.nan
        overlap_end = min(max_year, 2020.0) if np.isfinite(max_year) else np.nan
        overlap_years = (
            overlap_end - overlap_start if np.isfinite(overlap_start + overlap_end) else 0
        )
        rows.append(
            {
                "record_id": record["record_id"],
                "record_class": record["record_class"],
                "site_name": str(record.get("geo_siteName", "")),
                "species": str(record.get("paleoData_archiveSpecies", "")),
                **grid,
                "sst_source": ERSSTv6_SOURCE,
                "sst_file": str(ersst_path) if ersst_path else "",
                "sst_file_present": has_ersst,
                "proxy_min_year": min_year,
                "proxy_max_year": max_year,
                "overlap_start_year": overlap_start,
                "overlap_end_year": overlap_end,
                "time_overlap_years": max(0.0, overlap_years),
                "match_status": "matched_ready_for_alignment"
                if has_ersst and overlap_years > 0
                else "pending_ERSSTv6_raw_file_or_overlap",
            }
        )
    return pd.DataFrame(rows)


def build_sst_match_qa(match_table: pd.DataFrame) -> pd.DataFrame:
    if match_table.empty:
        return pd.DataFrame(
            [
                {
                    "check": "srca_sst_match_candidates",
                    "status": "blocked",
                    "detail": "No Sr/Ca records have validated coordinates and chronology.",
                }
            ]
        )
    return pd.DataFrame(
        [
            {
                "check": "coordinates_valid",
                "status": "pass"
                if match_table[["ERSSTv6_latitude", "ERSSTv6_longitude"]]
                .notna()
                .all()
                .all()
                else "fail",
                "detail": "Nearest ERSSTv6 grid cells were assigned from record coordinates.",
            },
            {
                "check": "time_overlap_positive",
                "status": "pass"
                if (match_table["time_overlap_years"] > 0).any()
                else "blocked",
                "detail": "At least one Sr/Ca record overlaps the Walter et al. 1950-2020 SST diagnostic interval.",
            },
            {
                "check": "ERSSTv6_raw_file_present",
                "status": "pass" if match_table["sst_file_present"].any() else "blocked",
                "detail": "ERSSTv6 NetCDF is required before extracting SST values for calibration.",
            },
        ]
    )


def validate_proxy_inventory_outputs(paths: ProjectPaths) -> pd.DataFrame:
    """Validate required inventory-stage outputs."""

    expected_files = [
        paths.source_manifest_csv,
        paths.proxy_inventory_csv,
        paths.proxy_timeseries_long_csv,
        paths.proxy_classification_csv,
        paths.proxy_inventory_qa_csv,
        paths.proxy_sst_match_csv,
        paths.proxy_sst_match_qa_csv,
        paths.seawater_support_screen_csv,
    ]

    rows: list[dict[str, object]] = []
    for path in expected_files:
        rows.append(
            {
                "path": str(path),
                "exists": path.exists(),
                "size_bytes": path.stat().st_size if path.exists() else 0,
                "status": "pass"
                if path.exists() and path.stat().st_size > 0
                else "fail",
            }
        )

    return pd.DataFrame(rows)


def decimal_year_to_month_index(year: float) -> int:
    """Bounded decimal-year to month index in {1..12}.

    Uses ``floor(frac * 12) + 1`` clamped to [1, 12]. This avoids impossible
    month-13 behavior and prevents late-December observations from rolling into
    the following January during proxy-SST alignment.
    """

    fraction = float(year) - math.floor(float(year))
    month = int(math.floor(fraction * 12.0)) + 1
    return min(12, max(1, month))


def decimal_year_to_month_start(year: float) -> pd.Timestamp:
    whole_year = int(math.floor(float(year)))
    month = decimal_year_to_month_index(year)
    return pd.Timestamp(year=whole_year, month=month, day=1)


def extract_ERSSTv6_calibration_pairs(
    timeseries_long: pd.DataFrame,
    match_table: pd.DataFrame,
    ERSSTv6_file: Path | str,
    return_accounting: bool = False,
) -> pd.DataFrame | tuple[pd.DataFrame, pd.DataFrame]:
    """Extract nearest-grid ERSSTv6 SST values for primary Sr/Ca observations.

    Only the primary Sr/Ca series contributes proxy values. The
    ``SrCaUncertainty`` series, when present, is matched by year and attached as
    the ``proxy_standard_error`` column so the WLS / measurement-error path can
    use it; it is never used as a proxy value. The ``SrCa_annual`` series is
    excluded from the monthly calibration. When ``return_accounting`` is True a
    second DataFrame documents, per record, how many monthly observations were
    dropped for each reason (outside the overlap window, ERSST SST unavailable,
    or a land/invalid ERSST cell).
    """

    import xarray as xr

    dataset = xr.open_dataset(ERSSTv6_file)
    if "sst" not in dataset:
        raise ValueError("ERSSTv6 dataset is missing required variable 'sst'.")

    match_lookup = match_table.set_index("record_id").to_dict("index")
    rows: list[dict[str, object]] = []
    accounting_rows: list[dict[str, object]] = []
    srca = timeseries_long.loc[timeseries_long["proxy_class"] == "srca"].copy()
    if "proxy_variable_name" in srca.columns:
        srca["_srca_role"] = srca["proxy_variable_name"].map(srca_series_role)
    else:
        srca["_srca_role"] = "primary"

    for record_id, group in srca.groupby("record_id"):
        primary = group.loc[group["_srca_role"] == "primary"]
        uncertainty = group.loc[group["_srca_role"] == "uncertainty"]
        annual = group.loc[group["_srca_role"] == "annual"]

        # Build a per-year measurement-error lookup from the uncertainty series.
        uncertainty_by_year: dict[float, float] = {}
        for item in uncertainty.to_dict("records"):
            unc_year = _as_float(item.get("year"))
            unc_value = _as_float(item.get("proxy_value"))
            if np.isfinite(unc_year) and np.isfinite(unc_value) and unc_value > 0:
                uncertainty_by_year[round(unc_year, 6)] = float(unc_value)

        account = {
            "record_id": record_id,
            "n_primary_srca_obs": int(len(primary)),
            "n_uncertainty_obs": int(len(uncertainty)),
            "n_annual_obs": int(len(annual)),
            "n_dropped_outside_overlap": 0,
            "n_dropped_missing_or_unavailable_sst": 0,
            "n_dropped_land_invalid_sst": 0,
            "n_retained_pairs": 0,
            "n_pairs_with_uncertainty": 0,
            "drop_reason_no_match_or_sst_file": "",
        }

        if record_id not in match_lookup:
            account["drop_reason_no_match_or_sst_file"] = "no_ERSSTv6_match_record"
            accounting_rows.append(account)
            continue
        match = match_lookup[record_id]
        if not bool(match.get("sst_file_present", False)):
            account["drop_reason_no_match_or_sst_file"] = "ERSSTv6_file_absent"
            accounting_rows.append(account)
            continue

        sst_series = dataset["sst"].sel(
            lat=float(match["ERSSTv6_latitude"]),
            lon=float(match["ERSSTv6_longitude"]),
            method="nearest",
        )
        overlap_start = _as_float(match.get("overlap_start_year"), default=-np.inf)
        overlap_end = _as_float(match.get("overlap_end_year"), default=np.inf)
        for item in primary.to_dict("records"):
            year = float(item["year"])
            if year < overlap_start or year > overlap_end:
                account["n_dropped_outside_overlap"] += 1
                continue
            timestamp = decimal_year_to_month_start(year)
            try:
                sst_value = float(sst_series.sel(time=timestamp, method="nearest").item())
            except (KeyError, ValueError, TypeError, OverflowError):
                account["n_dropped_missing_or_unavailable_sst"] += 1
                continue
            if not np.isfinite(sst_value) or sst_value < -90:
                account["n_dropped_land_invalid_sst"] += 1
                continue
            proxy_standard_error = uncertainty_by_year.get(round(year, 6), np.nan)
            if np.isfinite(proxy_standard_error):
                account["n_pairs_with_uncertainty"] += 1
            rows.append(
                {
                    "record_id": record_id,
                    "record_class": str(match.get("record_class", "")),
                    "site_name": str(match.get("site_name", "")),
                    "species": str(match.get("species", "")),
                    "year": year,
                    "sst_month": timestamp.strftime("%Y-%m-%d"),
                    "proxy_value": float(item["proxy_value"]),
                    "proxy_units": str(item.get("proxy_units", "")),
                    "proxy_variable_name": str(item.get("proxy_variable_name", "")),
                    "proxy_standard_error": float(proxy_standard_error)
                    if np.isfinite(proxy_standard_error)
                    else np.nan,
                    "paleoData_archiveSpecies": str(
                        item.get("paleoData_archiveSpecies", "")
                    ),
                    "sst_c": sst_value,
                    "sst_source": ERSSTv6_SOURCE,
                    "ERSSTv6_latitude": float(match["ERSSTv6_latitude"]),
                    "ERSSTv6_longitude": float(match["ERSSTv6_longitude"]),
                    "validation_block": record_id,
                    "validation_scheme": "record_level_block",
                }
            )
            account["n_retained_pairs"] += 1
        accounting_rows.append(account)

    pairs = pd.DataFrame(rows)
    if return_accounting:
        return pairs, pd.DataFrame(accounting_rows)
    return pairs


def fit_ols_calibration(data: pd.DataFrame, record_id: str) -> dict[str, object]:
    """Fit Sr/Ca = intercept + slope * SST using ordinary least squares."""

    required = {"proxy_value", "sst_c", "year"}
    missing = required.difference(data.columns)
    if missing:
        raise ValueError(f"Calibration input is missing columns: {sorted(missing)}")

    clean = data.dropna(subset=["proxy_value", "sst_c", "year"]).copy()
    if len(clean) < 3:
        raise ValueError("OLS calibration requires at least three paired observations.")

    y = clean["proxy_value"].astype(float)
    x_values = clean["sst_c"].astype(float).to_numpy()
    y_values = y.to_numpy()
    pearson_r = float(np.corrcoef(x_values, y_values)[0, 1])
    design = np.column_stack([np.ones(len(clean)), x_values])

    try:
        import statsmodels.api as sm

        x = sm.add_constant(clean["sst_c"].astype(float))
        result = sm.OLS(y, x).fit()
        intercept, slope = result.params
        intercept_se, slope_se = result.bse
        r_squared = float(result.rsquared)
    except ModuleNotFoundError:
        coefficients, _, _, _ = np.linalg.lstsq(design, y_values, rcond=None)
        intercept, slope = coefficients
        fitted = design @ coefficients
        residuals = y_values - fitted
        dof = max(len(y_values) - design.shape[1], 1)
        residual_variance = float((residuals @ residuals) / dof)
        covariance = residual_variance * np.linalg.inv(design.T @ design)
        intercept_se, slope_se = np.sqrt(np.diag(covariance))
        total_ss = float(((y_values - y_values.mean()) ** 2).sum())
        residual_ss = float((residuals**2).sum())
        r_squared = 1 - residual_ss / total_ss if total_ss > 0 else np.nan

    return {
        "record_id": record_id,
        "model": "OLS",
        "slope": float(slope),
        "intercept": float(intercept),
        "slope_se": float(slope_se),
        "intercept_se": float(intercept_se),
        "r_squared": float(r_squared),
        "pearson_r": pearson_r,
        "negative_srca_sst_relationship": bool(pearson_r < 0),
        "n": int(len(clean)),
        "overlap_start_year": float(clean["year"].min()),
        "overlap_end_year": float(clean["year"].max()),
        "validation_scheme": str(
            clean.get("validation_scheme", pd.Series(["record_level_block"])).iloc[0]
        ),
        "validation_block": str(
            clean.get("validation_block", pd.Series([record_id])).iloc[0]
        ),
        "sst_source": str(clean.get("sst_source", pd.Series([ERSSTv6_SOURCE])).iloc[0]),
        "calibration_status": "pass" if float(slope) < 0 else "review_non_negative_slope",
    }


def fit_wls_calibration(data: pd.DataFrame, record_id: str) -> dict[str, object] | None:
    """Fit WLS only when a documented Sr/Ca uncertainty column is present.

    Following DeLong et al. (2011), weights are inversely proportional to the
    measurement error variance. The Sr/Ca standard error
    (``proxy_standard_error``, sourced from the CoralHydro2k ``SrCaUncertainty``
    series) is required; the SST standard error (``sst_standard_error``) is
    optional and treated as zero when absent, so records carrying only a Sr/Ca
    uncertainty still receive a weighted fit. Records with no documented Sr/Ca
    uncertainty return ``None`` and never receive a fabricated weight.
    """

    if "proxy_standard_error" not in data.columns:
        return None

    work = data.copy()
    if "sst_standard_error" not in work.columns:
        work["sst_standard_error"] = 0.0

    clean = work.dropna(
        subset=["proxy_value", "sst_c", "year", "proxy_standard_error"]
    ).copy()
    clean["sst_standard_error"] = clean["sst_standard_error"].fillna(0.0)
    if len(clean) < 3:
        return None

    variance = clean["proxy_standard_error"].astype(float) ** 2 + clean[
        "sst_standard_error"
    ].astype(float) ** 2
    clean = clean.loc[variance > 0].copy()
    variance = variance.loc[clean.index]
    if len(clean) < 3:
        return None

    x_values = clean["sst_c"].astype(float).to_numpy()
    y_values = clean["proxy_value"].astype(float).to_numpy()
    weights = (1 / variance.astype(float)).to_numpy()
    pearson_r = float(
        np.corrcoef(x_values, y_values)[0, 1]
    )
    design = np.column_stack([np.ones(len(x_values)), x_values])
    try:
        import statsmodels.api as sm

        result = sm.WLS(y_values, sm.add_constant(x_values), weights=weights).fit()
        intercept, slope = result.params
        intercept_se, slope_se = result.bse
        r_squared = float(result.rsquared)
    except ModuleNotFoundError:
        weighted_design = design * weights[:, None]
        coefficients = np.linalg.solve(design.T @ weighted_design, design.T @ (weights * y_values))
        intercept, slope = coefficients
        fitted = design @ coefficients
        residuals = y_values - fitted
        dof = max(len(y_values) - design.shape[1], 1)
        residual_variance = float(np.sum(weights * residuals**2) / dof)
        covariance = residual_variance * np.linalg.inv(design.T @ weighted_design)
        intercept_se, slope_se = np.sqrt(np.diag(covariance))
        weighted_mean = float(np.average(y_values, weights=weights))
        total_ss = float(np.sum(weights * (y_values - weighted_mean) ** 2))
        residual_ss = float(np.sum(weights * residuals**2))
        r_squared = 1 - residual_ss / total_ss if total_ss > 0 else np.nan

    return {
        "record_id": record_id,
        "model": "WLS",
        "slope": float(slope),
        "intercept": float(intercept),
        "slope_se": float(slope_se),
        "intercept_se": float(intercept_se),
        "r_squared": float(r_squared),
        "pearson_r": pearson_r,
        "negative_srca_sst_relationship": bool(pearson_r < 0),
        "n": int(len(clean)),
        "overlap_start_year": float(clean["year"].min()),
        "overlap_end_year": float(clean["year"].max()),
        "validation_scheme": str(
            clean.get("validation_scheme", pd.Series(["record_level_block"])).iloc[0]
        ),
        "validation_block": str(
            clean.get("validation_block", pd.Series([record_id])).iloc[0]
        ),
        "sst_source": str(clean.get("sst_source", pd.Series([ERSSTv6_SOURCE])).iloc[0]),
        "calibration_status": "pass" if float(slope) < 0 else "review_non_negative_slope",
    }


def _first_nonempty(series: pd.Series, default: str = "") -> str:
    if series.empty:
        return default
    nonempty = series.dropna().astype(str)
    nonempty = nonempty.loc[nonempty.str.strip() != ""]
    return nonempty.iloc[0] if not nonempty.empty else default


def evaluate_bayesian_diagnostics(row: Mapping[str, object]) -> dict[str, object]:
    """Apply the strict Bayesian diagnostic gate for reconstruction use."""

    sampler_profile = str(row.get("sampler_profile", "")).strip()
    divergences = int(
        _as_float(
            row.get("divergences", row.get("divergence_count", np.nan)),
            default=np.nan,
        )
    ) if np.isfinite(
        _as_float(row.get("divergences", row.get("divergence_count", np.nan)))
    ) else -1
    rhat_max = _as_float(row.get("rhat_max"), default=np.nan)
    ess_bulk_min = _as_float(row.get("ess_bulk_min"), default=np.nan)
    ess_tail_min = _as_float(row.get("ess_tail_min"), default=np.nan)

    failures: list[str] = []
    if sampler_profile != BAYESIAN_SAMPLER_PROFILE:
        return {
            "bayesian_status": "screening_only",
            "diagnostic_failure_reason": "not_hardened_standardized_sampler",
            "use_for_reconstruction": False,
        }
    if divergences != BAYESIAN_DIVERGENCE_THRESHOLD:
        failures.append(f"divergences={divergences}")
    if not np.isfinite(rhat_max) or rhat_max > BAYESIAN_RHAT_MAX:
        failures.append(f"rhat_max={rhat_max} > {BAYESIAN_RHAT_MAX}")
    if not np.isfinite(ess_bulk_min) or ess_bulk_min < BAYESIAN_ESS_MIN:
        failures.append(f"ess_bulk_min={ess_bulk_min} < {BAYESIAN_ESS_MIN}")
    if not np.isfinite(ess_tail_min) or ess_tail_min < BAYESIAN_ESS_MIN:
        failures.append(f"ess_tail_min={ess_tail_min} < {BAYESIAN_ESS_MIN}")

    if failures:
        return {
            "bayesian_status": "failed_diagnostics",
            "diagnostic_failure_reason": "; ".join(failures),
            "use_for_reconstruction": False,
        }
    return {
        "bayesian_status": "pass",
        "diagnostic_failure_reason": "",
        "use_for_reconstruction": True,
    }


def _add_bayesian_diagnostic_columns(bayesian_table: pd.DataFrame) -> pd.DataFrame:
    table = bayesian_table.copy()
    if table.empty:
        for column in [
            "divergences",
            "bayesian_status",
            "diagnostic_failure_reason",
            "use_for_reconstruction",
        ]:
            if column not in table.columns:
                table[column] = []
        return table
    if "divergences" not in table.columns and "divergence_count" in table.columns:
        table["divergences"] = table["divergence_count"]
    if "sampler_profile" not in table.columns:
        table["sampler_profile"] = "screening_raw_sst"
    diagnostics = [evaluate_bayesian_diagnostics(row) for row in table.to_dict("records")]
    diag_table = pd.DataFrame(diagnostics)
    for column in diag_table.columns:
        table[column] = diag_table[column].to_numpy()
    return table


def _missing_scalar(value: object) -> bool:
    if value is None:
        return True
    try:
        if pd.isna(value):
            return True
    except TypeError:
        pass
    return str(value).strip() == ""


def normalize_bayesian_screening_table(
    bayesian_table: pd.DataFrame,
    inventory: pd.DataFrame,
    calibration_pairs: pd.DataFrame,
) -> pd.DataFrame:
    """Label existing Bayesian outputs and fill metadata needed for status gating."""

    if bayesian_table.empty:
        return pd.DataFrame(columns=BAYESIAN_CALIBRATION_COLUMNS)

    table = bayesian_table.copy()
    table["record_id"] = table["record_id"].astype(str)
    inventory_lookup = (
        inventory.assign(record_id=inventory["record_id"].astype(str))
        .set_index("record_id")
        .to_dict("index")
        if not inventory.empty and "record_id" in inventory.columns
        else {}
    )
    pair_lookup = {
        str(record_id): group.copy()
        for record_id, group in calibration_pairs.groupby("record_id")
    } if not calibration_pairs.empty and "record_id" in calibration_pairs.columns else {}

    rows: list[dict[str, object]] = []
    for row in table.to_dict("records"):
        record_id = str(row["record_id"])
        record = inventory_lookup.get(record_id, {})
        group = pair_lookup.get(record_id, pd.DataFrame())
        normalized = dict(row)

        if _missing_scalar(normalized.get("model")):
            normalized["model"] = "Bayesian"
        if _missing_scalar(normalized.get("record_class")):
            normalized["record_class"] = str(record.get("record_class", ""))
        if _missing_scalar(normalized.get("site_name")):
            normalized["site_name"] = str(
                record.get(
                    "geo_siteName",
                    _first_nonempty(group.get("site_name", pd.Series(dtype=str))),
                )
            )
        if _missing_scalar(normalized.get("species")):
            normalized["species"] = str(
                record.get(
                    "paleoData_archiveSpecies",
                    _first_nonempty(group.get("species", pd.Series(dtype=str))),
                )
            )
        if _missing_scalar(normalized.get("proxy_variable")):
            if "proxy_variable_name" in group.columns:
                normalized["proxy_variable"] = _first_nonempty(
                    group["proxy_variable_name"]
                )
            else:
                normalized["proxy_variable"] = str(normalized.get("proxy_variable_name", ""))
        if _missing_scalar(normalized.get("n_obs")):
            if not _missing_scalar(normalized.get("n")):
                normalized["n_obs"] = int(_as_float(normalized.get("n")))
            elif not group.empty:
                normalized["n_obs"] = int(len(group))
        if _missing_scalar(normalized.get("n")) and not _missing_scalar(
            normalized.get("n_obs")
        ):
            normalized["n"] = int(_as_float(normalized.get("n_obs")))
        if _missing_scalar(normalized.get("overlap_start")):
            if not _missing_scalar(normalized.get("overlap_start_year")):
                normalized["overlap_start"] = _as_float(
                    normalized.get("overlap_start_year")
                )
            elif "year" in group.columns and not group.empty:
                normalized["overlap_start"] = float(group["year"].min())
        if _missing_scalar(normalized.get("overlap_end")):
            if not _missing_scalar(normalized.get("overlap_end_year")):
                normalized["overlap_end"] = _as_float(normalized.get("overlap_end_year"))
            elif "year" in group.columns and not group.empty:
                normalized["overlap_end"] = float(group["year"].max())
        if _missing_scalar(normalized.get("overlap_start_year")) and not _missing_scalar(
            normalized.get("overlap_start")
        ):
            normalized["overlap_start_year"] = _as_float(normalized.get("overlap_start"))
        if _missing_scalar(normalized.get("overlap_end_year")) and not _missing_scalar(
            normalized.get("overlap_end")
        ):
            normalized["overlap_end_year"] = _as_float(normalized.get("overlap_end"))
        rows.append(normalized)

    normalized_table = _add_bayesian_diagnostic_columns(pd.DataFrame(rows))
    for column in BAYESIAN_CALIBRATION_COLUMNS:
        if column not in normalized_table.columns:
            normalized_table[column] = pd.NA
    return normalized_table[BAYESIAN_CALIBRATION_COLUMNS]


def evaluate_reconstruction_screen(
    bayesian_row: Mapping[str, object],
    calibration_group: pd.DataFrame,
) -> dict[str, object]:
    """Screen posterior SST inversion against the local ERSSTv6 calibration context."""

    if str(bayesian_row.get("bayesian_status", "not_run")) != "pass":
        return {
            "reconstruction_screen_status": "not_evaluated_bayesian_not_pass",
            "reconstruction_failure_reason": "",
        }

    p025 = _as_float(bayesian_row.get("posterior_predictive_sst_p025"))
    median = _as_float(bayesian_row.get("posterior_predictive_sst_median"))
    p975 = _as_float(bayesian_row.get("posterior_predictive_sst_p975"))
    if not all(np.isfinite(value) for value in [p025, median, p975]):
        return {
            "reconstruction_screen_status": "failed_posterior_sst_screen",
            "reconstruction_failure_reason": "missing_or_nonfinite_posterior_sst_interval",
        }
    if "sst_c" not in calibration_group.columns:
        return {
            "reconstruction_screen_status": "failed_posterior_sst_screen",
            "reconstruction_failure_reason": "missing_local_ERSSTv6_sst_context",
        }

    local_sst = calibration_group["sst_c"].dropna().astype(float)
    if local_sst.empty:
        return {
            "reconstruction_screen_status": "failed_posterior_sst_screen",
            "reconstruction_failure_reason": "empty_local_ERSSTv6_sst_context",
        }
    local_min = float(local_sst.min())
    local_max = float(local_sst.max())
    local_range = float(local_max - local_min)
    margin = max(local_range, 1.0)
    lower_bound = local_min - margin
    upper_bound = local_max + margin

    failures: list[str] = []
    if p025 < lower_bound:
        failures.append(
            f"posterior_sst_p025={p025:.3f} < local_ERSSTv6_lower_screen={lower_bound:.3f}"
        )
    if p975 > upper_bound:
        failures.append(
            f"posterior_sst_p975={p975:.3f} > local_ERSSTv6_upper_screen={upper_bound:.3f}"
        )
    if median < lower_bound or median > upper_bound:
        failures.append(
            f"posterior_sst_median={median:.3f} outside local_ERSSTv6_screen=[{lower_bound:.3f}, {upper_bound:.3f}]"
        )
    if failures:
        return {
            "reconstruction_screen_status": "failed_posterior_sst_screen",
            "reconstruction_failure_reason": (
                "posterior_sst_interval_outside_local_ERSSTv6_screen; "
                + "; ".join(failures)
            ),
        }
    return {
        "reconstruction_screen_status": "pass",
        "reconstruction_failure_reason": "",
    }


def build_calibration_status_table(
    inventory: pd.DataFrame,
    calibration_pairs: pd.DataFrame,
    ols_table: pd.DataFrame,
    wls_table: pd.DataFrame,
    bayesian_table: pd.DataFrame,
) -> pd.DataFrame:
    """Build the interpretive control table for reconstruction eligibility."""

    inventory_lookup = inventory.set_index("record_id").to_dict("index")
    ols_lookup = ols_table.set_index("record_id").to_dict("index") if not ols_table.empty else {}
    wls_lookup = wls_table.set_index("record_id").to_dict("index") if not wls_table.empty else {}
    bayesian_with_status = _add_bayesian_diagnostic_columns(bayesian_table)
    bayes_lookup = (
        bayesian_with_status.set_index("record_id").to_dict("index")
        if not bayesian_with_status.empty
        else {}
    )
    rows: list[dict[str, object]] = []

    for record_id, group in calibration_pairs.groupby("record_id"):
        record = inventory_lookup.get(record_id, {})
        ols = ols_lookup.get(record_id, {})
        wls = wls_lookup.get(record_id, {})
        bayes = bayes_lookup.get(record_id, {})
        bayes_status = bayes.get("bayesian_status", "not_run")
        diagnostic_reason = str(bayes.get("diagnostic_failure_reason", ""))
        if bayes_status == "not_run":
            diagnostic_reason = "missing_bayesian_fit"
        reconstruction_screen = evaluate_reconstruction_screen(bayes, group)
        use_for_reconstruction = (
            bool(bayes.get("use_for_reconstruction", False))
            and reconstruction_screen["reconstruction_screen_status"] == "pass"
        )
        record_class = str(record.get("record_class", ""))
        if not record_class and "record_class" in group.columns:
            record_class = str(group["record_class"].iloc[0])

        notes = (
            "Current calibration outputs are a record-level screening product; "
            "only rows with bayesian_status=pass are eligible for posterior SST reconstruction."
        )
        if bayes_status == "screening_only":
            notes += " Bayesian row is labeled screening-only because it was not fit with the hardened standardized sampler."
        if reconstruction_screen["reconstruction_screen_status"] == "failed_posterior_sst_screen":
            notes += " Posterior SST inversion failed the local ERSSTv6 reconstruction screen and is excluded from reconstruction outputs."

        rows.append(
            {
                "record_id": record_id,
                "record_class": record_class,
                "site_name": str(
                    record.get("geo_siteName", _first_nonempty(group.get("site_name", pd.Series(dtype=str))))
                ),
                "species": str(
                    record.get(
                        "paleoData_archiveSpecies",
                        _first_nonempty(group.get("species", pd.Series(dtype=str))),
                    )
                ),
                "proxy_variable": _first_nonempty(group["proxy_variable_name"]),
                "n_obs": int(len(group)),
                "overlap_start": float(group["year"].min()),
                "overlap_end": float(group["year"].max()),
                "ols_slope": _as_float(ols.get("slope")),
                "ols_r2": _as_float(ols.get("r_squared")),
                "ols_status": str(ols.get("calibration_status", "not_run")),
                "wls_status": str(
                    wls.get("calibration_status", "not_run_no_documented_uncertainty")
                ),
                "bayesian_status": str(bayes_status),
                "diagnostic_failure_reason": diagnostic_reason,
                "reconstruction_screen_status": str(
                    reconstruction_screen["reconstruction_screen_status"]
                ),
                "reconstruction_failure_reason": str(
                    reconstruction_screen["reconstruction_failure_reason"]
                ),
                "use_for_reconstruction": use_for_reconstruction,
                "notes": notes,
            }
        )

    return pd.DataFrame(rows, columns=CALIBRATION_STATUS_COLUMNS)


def synchronize_bayesian_reconstruction_flags(
    bayesian_table: pd.DataFrame,
    status_table: pd.DataFrame,
) -> pd.DataFrame:
    """Make Bayesian summary reconstruction flags match the status control table."""

    table = bayesian_table.copy()
    if table.empty:
        if "use_for_reconstruction" not in table.columns:
            table["use_for_reconstruction"] = []
        return table
    if status_table.empty or "record_id" not in status_table.columns:
        table["use_for_reconstruction"] = False
        return table

    status_lookup = (
        status_table.assign(record_id=status_table["record_id"].astype(str))
        .set_index("record_id")["use_for_reconstruction"]
        .astype(bool)
        .to_dict()
    )
    table["record_id"] = table["record_id"].astype(str)
    table["use_for_reconstruction"] = (
        table["record_id"].map(status_lookup).fillna(False).astype(bool)
    )
    return table


def _back_transform_standardized_coefficients(
    alpha_samples: np.ndarray,
    beta_standardized_samples: np.ndarray,
    x_mean: float,
    x_sd: float,
) -> tuple[np.ndarray, np.ndarray]:
    raw_slope = beta_standardized_samples / x_sd
    raw_intercept = alpha_samples - raw_slope * x_mean
    return raw_slope, raw_intercept


def freeze_screening_outputs(paths: ProjectPaths) -> None:
    """Preserve the existing first-pass screen before hardened refits overwrite it."""

    for source, destination in [
        (paths.proxy_calibration_ols_csv, paths.proxy_calibration_ols_screening_csv),
        (
            paths.proxy_calibration_bayesian_csv,
            paths.proxy_calibration_bayesian_screening_csv,
        ),
    ]:
        if source.exists() and not destination.exists():
            destination.write_bytes(source.read_bytes())


def write_posterior_sst_outputs(
    paths: ProjectPaths,
    status_table: pd.DataFrame,
    posterior_ensembles: Mapping[str, dict[str, object]],
) -> None:
    """Write posterior SST ensemble outputs for diagnostic-passing records only."""

    import xarray as xr

    passing = status_table.loc[status_table["use_for_reconstruction"] == True].copy()  # noqa: E712
    ensemble_arrays: list[np.ndarray] = []
    record_ids: list[str] = []
    years: list[float] = []
    months: list[str] = []
    ensemble_members = 0
    for record_id in passing["record_id"].astype(str):
        payload = posterior_ensembles.get(record_id)
        if not payload:
            continue
        values = np.asarray(payload["values"], dtype=float)
        if values.ndim != 2 or values.shape[0] == 0 or values.shape[1] == 0:
            continue
        if ensemble_members == 0:
            ensemble_members = values.shape[1]
        values = values[:, :ensemble_members]
        ensemble_arrays.append(values)
        record_ids.extend([record_id] * values.shape[0])
        years.extend(np.asarray(payload["year"], dtype=float).tolist())
        months.extend(np.asarray(payload["month"], dtype=str).tolist())

    if ensemble_arrays:
        posterior_sst = np.vstack(ensemble_arrays)
        member_coord = np.arange(posterior_sst.shape[1], dtype=int)
    else:
        posterior_sst = np.empty((0, DEFAULT_POSTERIOR_ENSEMBLE_MEMBERS), dtype=float)
        member_coord = np.arange(DEFAULT_POSTERIOR_ENSEMBLE_MEMBERS, dtype=int)

    dataset = xr.Dataset(
        data_vars={
            "posterior_sst": (
                ("observation", "ensemble_member"),
                posterior_sst,
                {"units": "degC"},
            ),
            "record_id": ("observation", np.asarray(record_ids, dtype=str)),
            "year": ("observation", np.asarray(years, dtype=float)),
            "sst_month": ("observation", np.asarray(months, dtype=str)),
        },
        coords={
            "observation": np.arange(posterior_sst.shape[0], dtype=int),
            "ensemble_member": member_coord,
        },
        attrs={
            "description": "Posterior SST ensemble for CoralHydro2k Sr/Ca records passing strict Bayesian diagnostics.",
            "filter": "use_for_reconstruction == true",
        },
    )
    paths.proxy_posterior_sst_ensemble_nc.parent.mkdir(parents=True, exist_ok=True)
    dataset.to_netcdf(paths.proxy_posterior_sst_ensemble_nc)

    summary_rows: list[dict[str, object]] = []
    if posterior_sst.size:
        ensemble_df = pd.DataFrame(
            {
                "record_id": record_ids,
                "year": years,
                "mean": np.nanmean(posterior_sst, axis=1),
                "p025": np.nanquantile(posterior_sst, 0.025, axis=1),
                "p975": np.nanquantile(posterior_sst, 0.975, axis=1),
            }
        )
        status_lookup = status_table.set_index("record_id").to_dict("index")
        for record_id, group in ensemble_df.groupby("record_id"):
            meta = status_lookup.get(record_id, {})
            summary_rows.append(
                {
                    "record_id": record_id,
                    "record_class": str(meta.get("record_class", "")),
                    "site_name": str(meta.get("site_name", "")),
                    "species": str(meta.get("species", "")),
                    "n_observations": int(len(group)),
                    "n_ensemble_members": int(posterior_sst.shape[1]),
                    "year_start": float(group["year"].min()),
                    "year_end": float(group["year"].max()),
                    "posterior_sst_mean": float(group["mean"].mean()),
                    "posterior_sst_p025": float(group["p025"].quantile(0.025)),
                    "posterior_sst_p975": float(group["p975"].quantile(0.975)),
                    "status": "pass",
                }
            )
    pd.DataFrame(summary_rows, columns=RECONSTRUCTION_SUMMARY_COLUMNS).to_csv(
        paths.proxy_reconstruction_summary_csv, index=False
    )
    write_posterior_sst_examples_figure(
        paths.proxy_posterior_sst_examples_png,
        posterior_sst,
        record_ids,
        years,
    )


def write_posterior_sst_examples_figure(
    figure_path: Path,
    posterior_sst: np.ndarray,
    record_ids: list[str],
    years: list[float],
) -> None:
    """Write example posterior SST traces, or an explicit no-passing-record figure."""

    cache_dir = figure_path.parent.parent / "logs" / "qa" / "matplotlib-cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    os.environ["MPLCONFIGDIR"] = str(cache_dir)
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    figure_path.parent.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(10, 5))
    if posterior_sst.size and record_ids:
        first_record = record_ids[0]
        mask = np.asarray(record_ids) == first_record
        x = np.asarray(years)[mask]
        y = posterior_sst[mask, :]
        order = np.argsort(x)
        x = x[order]
        y = y[order, :]
        for member in range(min(10, y.shape[1])):
            ax.plot(x, y[:, member], color="#4c78a8", alpha=0.25, linewidth=0.8)
        ax.plot(x, np.nanmedian(y, axis=1), color="#222222", linewidth=1.5)
        ax.set_title(f"Posterior SST ensemble example: {first_record}")
        ax.set_xlabel("Year")
        ax.set_ylabel("SST (degC)")
    else:
        ax.text(
            0.5,
            0.5,
            "No Bayesian fits passed strict diagnostics; no posterior SST reconstruction generated.",
            ha="center",
            va="center",
            wrap=True,
        )
        ax.set_axis_off()
    fig.tight_layout()
    fig.savefig(figure_path, dpi=200)
    plt.close(fig)


def build_publication_summary_table(
    inventory: pd.DataFrame,
    status_table: pd.DataFrame,
    bayesian_table: pd.DataFrame,
    reconstruction_summary: pd.DataFrame,
    qa_table: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize the final Sr/Ca-SST screening workflow for report outputs."""

    inventory_counts = (
        inventory["record_class"].value_counts().to_dict()
        if "record_class" in inventory.columns
        else {}
    )
    status_counts = (
        status_table["reconstruction_screen_status"].value_counts().to_dict()
        if "reconstruction_screen_status" in status_table.columns
        else {}
    )
    qa_all_pass = (
        bool(qa_table["status"].eq("pass").all())
        if not qa_table.empty and "status" in qa_table.columns
        else False
    )
    bayesian_rows = int(len(bayesian_table))
    bayesian_pass = int(
        bayesian_table["bayesian_status"].eq("pass").sum()
        if "bayesian_status" in bayesian_table.columns
        else 0
    )
    divergences_total = int(
        bayesian_table["divergences"].fillna(0).sum()
        if "divergences" in bayesian_table.columns and not bayesian_table.empty
        else 0
    )
    rhat_max = float(
        bayesian_table["rhat_max"].max()
        if "rhat_max" in bayesian_table.columns and not bayesian_table.empty
        else np.nan
    )
    ess_bulk_min = float(
        bayesian_table["ess_bulk_min"].min()
        if "ess_bulk_min" in bayesian_table.columns and not bayesian_table.empty
        else np.nan
    )
    ess_tail_min = float(
        bayesian_table["ess_tail_min"].min()
        if "ess_tail_min" in bayesian_table.columns and not bayesian_table.empty
        else np.nan
    )
    final_records = int(
        status_table["use_for_reconstruction"].astype(bool).sum()
        if "use_for_reconstruction" in status_table.columns
        else 0
    )

    rows = [
        {
            "metric": "paired_srca_d18o_records",
            "value": int(inventory_counts.get("paired_srca_d18o", 0)),
            "status": "source_check",
            "interpretation": "Published paired Sr/Ca-d18O proxy records in the canonical CoralHydro2k inventory.",
        },
        {
            "metric": "srca_only_records",
            "value": int(inventory_counts.get("srca_only", 0)),
            "status": "source_check",
            "interpretation": "Published unpaired Sr/Ca proxy records in the canonical CoralHydro2k inventory.",
        },
        {
            "metric": "d18o_only_records",
            "value": int(inventory_counts.get("d18o_only", 0)),
            "status": "source_check",
            "interpretation": "Coral d18O-only records are not direct SST calibration records in this workflow.",
        },
        {
            "metric": "candidate_calibration_records",
            "value": int(len(status_table)),
            "status": "screening",
            "interpretation": "Sr/Ca-bearing records matched to ERSSTv6 before model-quality filtering.",
        },
        {
            "metric": "ols_calibration_records",
            "value": int(status_table["ols_status"].eq("pass").sum())
            if "ols_status" in status_table.columns
            else 0,
            "status": "screening",
            "interpretation": "Records passing the negative Sr/Ca-SST diagnostic and OLS fitting step.",
        },
        {
            "metric": "wls_calibration_records",
            "value": int(
                status_table["wls_status"].astype(str).str.lower().eq("pass").sum()
            )
            if "wls_status" in status_table.columns
            else 0,
            "status": "documented_uncertainty_only",
            "interpretation": "WLS is limited to records with documented uncertainty inputs; none are invented.",
        },
        {
            "metric": "bayesian_fit_records",
            "value": bayesian_rows,
            "status": "diagnostic_gate",
            "interpretation": "Record-level PyMC calibrations fit with standardized ERSSTv6 predictors.",
        },
        {
            "metric": "bayesian_diagnostic_pass_records",
            "value": bayesian_pass,
            "status": "pass" if bayesian_pass == bayesian_rows else "review",
            "interpretation": "Rows passing divergences, Rhat, bulk ESS, and tail ESS criteria.",
        },
        {
            "metric": "bayesian_total_divergences",
            "value": divergences_total,
            "status": "pass" if divergences_total == 0 else "review",
            "interpretation": "Total NUTS divergences across retained Bayesian calibration rows.",
        },
        {
            "metric": "bayesian_max_rhat",
            "value": rhat_max,
            "status": "pass" if np.isfinite(rhat_max) and rhat_max <= BAYESIAN_RHAT_MAX else "review",
            "interpretation": "Maximum Rhat across Bayesian calibration parameters.",
        },
        {
            "metric": "bayesian_min_bulk_ess",
            "value": ess_bulk_min,
            "status": "pass" if np.isfinite(ess_bulk_min) and ess_bulk_min >= BAYESIAN_ESS_MIN else "review",
            "interpretation": "Minimum bulk effective sample size across Bayesian calibration parameters.",
        },
        {
            "metric": "bayesian_min_tail_ess",
            "value": ess_tail_min,
            "status": "pass" if np.isfinite(ess_tail_min) and ess_tail_min >= BAYESIAN_ESS_MIN else "review",
            "interpretation": "Minimum tail effective sample size across Bayesian calibration parameters.",
        },
        {
            "metric": "reconstruction_screen_pass_records",
            "value": int(status_counts.get("pass", 0)),
            "status": "pass",
            "interpretation": "Records passing the local ERSSTv6 posterior-SST inversion screen.",
        },
        {
            "metric": "reconstruction_screen_failed_records",
            "value": int(status_counts.get("failed_posterior_sst_screen", 0)),
            "status": "excluded",
            "interpretation": "Clean-sampler records excluded because posterior SST inversion was unstable or outside the local SST context.",
        },
        {
            "metric": "final_reconstruction_records",
            "value": final_records,
            "status": "final_screened",
            "interpretation": "Records included in posterior SST ensemble outputs after all gates.",
        },
        {
            "metric": "reconstruction_summary_records",
            "value": int(len(reconstruction_summary)),
            "status": "pass"
            if int(len(reconstruction_summary)) == final_records
            else "review",
            "interpretation": "Rows written to the final reconstruction summary table.",
        },
        {
            "metric": "qa_checks_passed",
            "value": int(qa_table["status"].eq("pass").sum())
            if "status" in qa_table.columns
            else 0,
            "status": "pass" if qa_all_pass else "review",
            "interpretation": "Calibration QA checks passing in the current run.",
        },
    ]
    return pd.DataFrame(rows, columns=PUBLICATION_SUMMARY_COLUMNS)


def _set_publication_matplotlib_cache(paths: ProjectPaths) -> None:
    cache_dir = paths.proxy_publication_qa_csv.parent / "matplotlib-cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    os.environ["MPLCONFIGDIR"] = str(cache_dir)


def write_publication_summary_figure(
    paths: ProjectPaths,
    inventory: pd.DataFrame,
    status_table: pd.DataFrame,
    reconstruction_summary: pd.DataFrame,
) -> None:
    """Write a publication-ready multipanel summary figure."""

    _set_publication_matplotlib_cache(paths)
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    figure_data = status_table.copy()
    if not inventory.empty:
        metadata = inventory[
            [
                column
                for column in ["record_id", "geo_latitude", "geo_longitude"]
                if column in inventory.columns
            ]
        ].drop_duplicates("record_id")
        figure_data = figure_data.merge(metadata, on="record_id", how="left")

    figure_data["plot_status"] = "Not fit or not eligible"
    figure_data.loc[
        figure_data.get("reconstruction_screen_status", pd.Series(dtype=str)).eq(
            "failed_posterior_sst_screen"
        ),
        "plot_status",
    ] = "Excluded after reconstruction screen"
    figure_data.loc[
        figure_data.get("use_for_reconstruction", pd.Series(dtype=bool)).astype(bool),
        "plot_status",
    ] = "Posterior ensemble retained"

    colors = {
        "Posterior ensemble retained": "#2f7d4f",
        "Excluded after reconstruction screen": "#c9862b",
        "Not fit or not eligible": "#7a7a7a",
    }
    funnel_labels = [
        "Sr/Ca candidates",
        "OLS screen",
        "Bayesian diagnostics",
        "Final ensemble",
    ]
    funnel_counts = [
        int(len(status_table)),
        int(status_table.get("ols_status", pd.Series(dtype=str)).eq("pass").sum()),
        int(
            status_table.get("bayesian_status", pd.Series(dtype=str))
            .eq("pass")
            .sum()
        ),
        int(status_table.get("use_for_reconstruction", pd.Series(dtype=bool)).astype(bool).sum()),
    ]

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.5), constrained_layout=True)
    ax = axes[0, 0]
    bars = ax.bar(funnel_labels, funnel_counts, color=["#4c78a8", "#4c78a8", "#4c78a8", "#2f7d4f"])
    ax.set_title("A. Record-level calibration funnel", loc="left", fontweight="bold")
    ax.set_ylabel("Records")
    ax.set_ylim(0, max(funnel_counts) * 1.18)
    ax.tick_params(axis="x", rotation=20)
    for bar, count in zip(bars, funnel_counts):
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            bar.get_height() + max(funnel_counts) * 0.03,
            f"{count}",
            ha="center",
            va="bottom",
            fontsize=10,
        )

    ax = axes[0, 1]
    for status_label, group in figure_data.groupby("plot_status"):
        ax.scatter(
            group["geo_longitude"],
            group["geo_latitude"],
            s=34,
            alpha=0.78,
            color=colors[status_label],
            edgecolor="white",
            linewidth=0.4,
            label=status_label,
        )
    ax.axhline(0, color="#d0d0d0", linewidth=0.8)
    ax.set_xlim(-180, 180)
    ax.set_ylim(-35, 35)
    ax.set_xlabel("Longitude")
    ax.set_ylabel("Latitude")
    ax.set_title("B. Spatial distribution of screened records", loc="left", fontweight="bold")
    ax.legend(frameon=False, fontsize=8, loc="lower left")

    ax = axes[1, 0]
    valid_r2 = figure_data.dropna(subset=["ols_r2"]).copy()
    x_positions = {
        "Posterior ensemble retained": 0,
        "Excluded after reconstruction screen": 1,
    }
    for status_label in x_positions:
        group = valid_r2.loc[valid_r2["plot_status"] == status_label]
        jitter = np.linspace(-0.16, 0.16, max(len(group), 1))[: len(group)]
        ax.scatter(
            np.full(len(group), x_positions[status_label]) + jitter,
            group["ols_r2"],
            color=colors[status_label],
            alpha=0.75,
            s=28,
            edgecolor="white",
            linewidth=0.3,
        )
        if not group.empty:
            ax.boxplot(
                group["ols_r2"],
                positions=[x_positions[status_label]],
                widths=0.42,
                showfliers=False,
                patch_artist=True,
                boxprops={"facecolor": "none", "edgecolor": "#333333"},
                medianprops={"color": "#111111", "linewidth": 1.5},
                whiskerprops={"color": "#333333"},
                capprops={"color": "#333333"},
            )
    ax.set_xticks(list(x_positions.values()))
    ax.set_xticklabels(list(x_positions.keys()), rotation=12, ha="right")
    ax.set_ylabel("OLS $R^2$")
    ax.set_ylim(-0.02, 1.02)
    ax.set_title("C. OLS skill by reconstruction status", loc="left", fontweight="bold")

    ax = axes[1, 1]
    if reconstruction_summary.empty:
        ax.text(
            0.5,
            0.5,
            "No records passed the final posterior SST reconstruction screen.",
            ha="center",
            va="center",
            transform=ax.transAxes,
        )
        ax.set_axis_off()
    else:
        recon = reconstruction_summary.sort_values("posterior_sst_mean").reset_index(drop=True)
        y = np.arange(len(recon))
        ax.hlines(
            y,
            recon["posterior_sst_p025"],
            recon["posterior_sst_p975"],
            color="#9bb7cf",
            linewidth=1.3,
            alpha=0.78,
        )
        ax.scatter(recon["posterior_sst_mean"], y, color="#2f7d4f", s=20, zorder=3)
        ax.set_xlabel("Posterior SST (degC)")
        ax.set_ylabel("Retained records, sorted by mean SST")
        ax.set_yticks([])
        ax.set_title("D. Posterior SST ensemble summaries", loc="left", fontweight="bold")
    for axis in axes.ravel():
        axis.spines["top"].set_visible(False)
        axis.spines["right"].set_visible(False)
    fig.suptitle(
        "CoralHydro2k Sr/Ca-SST calibration screening and reconstruction eligibility",
        fontsize=14,
        fontweight="bold",
    )
    caption = (
        "Canonical source: Walter et al. 2022 NOAA/NCEI CoralHydro2k proxy database; "
        "SST source: NOAA ERSSTv6. Final ensembles require Bayesian diagnostic pass "
        "and local ERSSTv6 posterior-inversion screen pass."
    )
    fig.text(0.01, 0.005, caption, fontsize=8, color="#444444")
    paths.proxy_publication_summary_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(paths.proxy_publication_summary_png, dpi=300, bbox_inches="tight")
    fig.savefig(paths.proxy_publication_summary_pdf, bbox_inches="tight")
    plt.close(fig)


def _html_table(data: pd.DataFrame, columns: list[str], max_rows: int | None = None) -> str:
    view = data.loc[:, [column for column in columns if column in data.columns]].copy()
    if max_rows is not None:
        view = view.head(max_rows)
    rows = ["<table>", "<thead><tr>"]
    for column in view.columns:
        rows.append(f"<th>{html.escape(str(column))}</th>")
    rows.append("</tr></thead><tbody>")
    for record in view.to_dict("records"):
        rows.append("<tr>")
        for column in view.columns:
            value = record[column]
            if isinstance(value, float):
                cell = f"{value:.3g}" if np.isfinite(value) else ""
            else:
                cell = "" if pd.isna(value) else str(value)
            rows.append(f"<td>{html.escape(cell)}</td>")
        rows.append("</tr>")
    rows.append("</tbody></table>")
    return "\n".join(rows)


def write_publication_report(
    paths: ProjectPaths,
    summary_table: pd.DataFrame,
    status_table: pd.DataFrame,
    bayesian_table: pd.DataFrame,
    reconstruction_summary: pd.DataFrame,
    qa_table: pd.DataFrame,
) -> None:
    """Write a compact manuscript-style HTML report for the final screen."""

    summary = summary_table.set_index("metric")["value"].to_dict()
    excluded = status_table.loc[
        status_table.get("reconstruction_screen_status", pd.Series(dtype=str)).eq(
            "failed_posterior_sst_screen"
        )
    ].copy()
    excluded = excluded.sort_values("ols_r2", na_position="first")
    report_date = datetime.now(timezone.utc).date().isoformat()
    figure_rel = "../figures/coralhydro2k_proxy_publication_summary.png"
    examples_rel = "../figures/coralhydro2k_proxy_posterior_sst_examples.png"
    css = """
    body { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; line-height: 1.55; color: #202124; margin: 2.2rem auto; max-width: 1040px; padding: 0 1.2rem; }
    h1, h2, h3 { line-height: 1.25; }
    h1 { font-size: 2rem; margin-bottom: 0.25rem; }
    h2 { margin-top: 2rem; border-bottom: 1px solid #ddd; padding-bottom: 0.25rem; }
    .meta { color: #555; margin-top: 0; }
    .callout { border-left: 4px solid #2f7d4f; background: #f4faf6; padding: 0.85rem 1rem; }
    .warning { border-left-color: #c9862b; background: #fff8ef; }
    img { max-width: 100%; height: auto; border: 1px solid #e0e0e0; }
    table { border-collapse: collapse; width: 100%; font-size: 0.88rem; margin: 1rem 0; }
    th, td { border: 1px solid #ddd; padding: 0.4rem 0.5rem; text-align: left; vertical-align: top; }
    th { background: #f2f2f2; }
    code { background: #f5f5f5; padding: 0.1rem 0.25rem; }
    .caption { color: #555; font-size: 0.9rem; margin-top: 0.35rem; }
    """
    html_text = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>CoralHydro2k Sr/Ca-SST Calibration Screening Report</title>
<style>{css}</style>
</head>
<body>
<h1>CoralHydro2k Sr/Ca-SST Calibration Screening Report</h1>
<p class="meta">Name: Robert J. Dellinger | Rendered date: {report_date}</p>

<h2>Objective</h2>
<p>This report summarizes the final record-level CoralHydro2k Sr/Ca-SST screening workflow. It identifies Sr/Ca-bearing records suitable for posterior SST ensemble output after Bayesian diagnostic checks and a local ERSSTv6 posterior-inversion screen. It is not a claim that all CoralHydro2k coral proxies are direct SST reconstructions.</p>

<h2>Source</h2>
<p>The canonical proxy source is Walter et al. (2022), <em>NOAA/WDS Paleoclimatology - CoralHydro2k Database (Common Era coral d18O and Sr/Ca data compilation)</em>, DOI <a href="https://doi.org/10.25921/yp94-v135">10.25921/yp94-v135</a>, version 1.0.0. The database is described by Walter et al. (2023), Earth System Science Data, DOI <a href="https://doi.org/10.5194/essd-15-2081-2023">10.5194/essd-15-2081-2023</a>. The SST source is NOAA ERSSTv6 following the nearest-grid diagnostic approach used by Walter et al. (2023).</p>

<h2>Methods</h2>
<p>Records are inventoried from the official CoralHydro2k proxy serialization and classified as Sr/Ca-only, coral d18O-only, or paired Sr/Ca-d18O. Direct calibration is restricted to Sr/Ca-bearing records. Coral d18O-only records remain hydrologic or proxy-system modeling targets because coral d18O reflects both temperature and seawater d18O.</p>
<p>For each eligible Sr/Ca record, the workflow extracts local monthly ERSSTv6 from the nearest 2-degree grid cell, aligns proxy and SST observations, and fits OLS where the Sr/Ca-SST diagnostic relationship is negative. WLS is only reported when documented uncertainty fields justify weighting. Bayesian calibration uses PyMC with standardized SST predictors, four chains, 4000 draws, 2000 tuning iterations, target_accept=0.95, and fixed random seed 20260609.</p>
<p>Final posterior SST ensembles require two gates: Bayesian diagnostics must pass zero divergences, Rhat <= 1.01, bulk ESS >= 400, and tail ESS >= 400; the posterior SST inversion must also remain within a local ERSSTv6 screen so numerically stable sampler output does not become an implausible reconstruction.</p>

<h2>Results</h2>
<div class="callout">
<p><strong>Final retained posterior ensemble records:</strong> {summary.get("final_reconstruction_records", 0)} of {summary.get("candidate_calibration_records", 0)} Sr/Ca-bearing candidates.</p>
<p><strong>Bayesian diagnostics:</strong> {summary.get("bayesian_diagnostic_pass_records", 0)} of {summary.get("bayesian_fit_records", 0)} fitted records passed, with total divergences = {summary.get("bayesian_total_divergences", "")}, max Rhat = {summary.get("bayesian_max_rhat", "")}, min bulk ESS = {summary.get("bayesian_min_bulk_ess", "")}, and min tail ESS = {summary.get("bayesian_min_tail_ess", "")}.</p>
</div>
<p><img src="{figure_rel}" alt="CoralHydro2k Sr/Ca-SST publication summary figure"></p>
<p class="caption">Figure 1. Record-level calibration funnel, spatial screening status, OLS skill distribution, and posterior SST interval summaries for retained records.</p>
<p><img src="{examples_rel}" alt="Example CoralHydro2k posterior SST traces"></p>
<p class="caption">Figure 2. Example posterior SST ensemble traces from the retained reconstruction output.</p>

<h2>Summary Metrics</h2>
{_html_table(summary_table, PUBLICATION_SUMMARY_COLUMNS)}

<h2>Excluded After Reconstruction Screen</h2>
<p class="callout warning">These rows sampled cleanly under NUTS but were excluded from posterior SST ensemble output because the inverse Sr/Ca-to-SST transformation produced posterior SST intervals outside the local ERSSTv6 screen.</p>
{_html_table(excluded, ["record_id", "record_class", "site_name", "species", "ols_r2", "reconstruction_failure_reason"], max_rows=25)}

<h2>Retained Reconstruction Summary</h2>
{_html_table(reconstruction_summary, ["record_id", "record_class", "site_name", "species", "n_observations", "year_start", "year_end", "posterior_sst_mean", "posterior_sst_p025", "posterior_sst_p975"], max_rows=25)}

<h2>QA</h2>
{_html_table(qa_table, ["check", "status", "detail"])}

<h2>Interpretation Limits</h2>
<p>This output is a defensible record-level screening and calibration product. It should be cited as a workflow identifying Sr/Ca records appropriate for posterior SST ensemble output, not as a final Common Era SST reconstruction for all CoralHydro2k records. Records excluded by the reconstruction screen may still be useful for site-specific review, paired Sr/Ca-d18O interpretation, or proxy-system modeling.</p>
</body>
</html>
"""
    paths.proxy_final_report_html.parent.mkdir(parents=True, exist_ok=True)
    paths.proxy_final_report_html.write_text(html_text, encoding="utf-8")


def write_publication_quality_outputs(
    project_root: Path | str = ".",
    out_dir: Path | str | None = None,
    qa_dir: Path | str | None = None,
    tables_dir: Path | str | None = None,
) -> ProjectPaths:
    """Write final report, publication figure, summary table, and QA log."""

    paths = get_project_paths(
        project_root,
        proxy_processed_dir=out_dir,
        qa_dir=qa_dir,
        tables_dir=tables_dir,
    )
    ensure_workflow_directories(paths)
    required = [
        paths.proxy_inventory_csv,
        paths.proxy_calibration_status_csv,
        paths.proxy_calibration_bayesian_csv,
        paths.proxy_reconstruction_summary_csv,
        paths.proxy_calibration_qa_csv,
    ]
    missing = [str(path) for path in required if not path.exists()]
    if missing:
        raise FileNotFoundError(
            "Publication outputs require completed proxy calibration outputs: "
            + "; ".join(missing)
        )

    inventory = pd.read_csv(paths.proxy_inventory_csv)
    status_table = pd.read_csv(paths.proxy_calibration_status_csv)
    bayesian_table = pd.read_csv(paths.proxy_calibration_bayesian_csv)
    reconstruction_summary = pd.read_csv(paths.proxy_reconstruction_summary_csv)
    qa_table = pd.read_csv(paths.proxy_calibration_qa_csv)
    summary_table = build_publication_summary_table(
        inventory=inventory,
        status_table=status_table,
        bayesian_table=bayesian_table,
        reconstruction_summary=reconstruction_summary,
        qa_table=qa_table,
    )
    summary_table.to_csv(paths.proxy_publication_summary_csv, index=False)
    write_publication_summary_figure(
        paths=paths,
        inventory=inventory,
        status_table=status_table,
        reconstruction_summary=reconstruction_summary,
    )
    write_publication_report(
        paths=paths,
        summary_table=summary_table,
        status_table=status_table,
        bayesian_table=bayesian_table,
        reconstruction_summary=reconstruction_summary,
        qa_table=qa_table,
    )

    publication_qa = pd.DataFrame(
        [
            {
                "check": "publication_summary_table_written",
                "status": "pass" if paths.proxy_publication_summary_csv.exists() else "fail",
                "detail": str(paths.proxy_publication_summary_csv),
            },
            {
                "check": "publication_summary_figure_png_written",
                "status": "pass" if paths.proxy_publication_summary_png.exists() else "fail",
                "detail": str(paths.proxy_publication_summary_png),
            },
            {
                "check": "publication_summary_figure_pdf_written",
                "status": "pass" if paths.proxy_publication_summary_pdf.exists() else "fail",
                "detail": str(paths.proxy_publication_summary_pdf),
            },
            {
                "check": "publication_report_html_written",
                "status": "pass" if paths.proxy_final_report_html.exists() else "fail",
                "detail": str(paths.proxy_final_report_html),
            },
            {
                "check": "publication_reconstruction_gate_consistency",
                "status": "pass"
                if int(summary_table.set_index("metric").loc["final_reconstruction_records", "value"])
                == int(len(reconstruction_summary))
                else "fail",
                "detail": "Final reconstruction count matches reconstruction summary rows.",
            },
        ]
    )
    publication_qa.to_csv(paths.proxy_publication_qa_csv, index=False)
    return paths


def fit_bayesian_calibration(
    data: pd.DataFrame,
    record_id: str,
    draws: int = DEFAULT_BAYESIAN_DRAWS,
    tune: int = DEFAULT_BAYESIAN_TUNE,
    chains: int = DEFAULT_BAYESIAN_CHAINS,
    target_accept: float = DEFAULT_BAYESIAN_TARGET_ACCEPT,
    random_seed: int = DEFAULT_BAYESIAN_RANDOM_SEED,
    posterior_ensemble_members: int = DEFAULT_POSTERIOR_ENSEMBLE_MEMBERS,
) -> dict[str, object]:
    """Fit a weakly informative PyMC Sr/Ca-SST calibration model."""

    clean = data.dropna(subset=["proxy_value", "sst_c", "year"]).copy()
    if len(clean) < 5:
        raise ValueError("Bayesian calibration requires at least five paired observations.")

    import arviz as az
    import pymc as pm

    x = clean["sst_c"].astype(float).to_numpy()
    y = clean["proxy_value"].astype(float).to_numpy()
    x_mean = float(np.mean(x))
    x_sd = float(np.std(x, ddof=0))
    if not np.isfinite(x_sd) or x_sd <= 0:
        raise ValueError("Bayesian calibration requires nonzero SST variance.")
    x_standardized = (x - x_mean) / x_sd

    with pm.Model() as model:
        alpha = pm.Uniform("Alpha", lower=5.0, upper=15.0)
        beta_standardized = pm.Uniform(
            "Beta_standardized", lower=-0.1 * x_sd, upper=0.0
        )
        sigma = pm.HalfCauchy("sigma", beta=10.0)
        pm.Normal(
            "y",
            mu=alpha + beta_standardized * x_standardized,
            sigma=sigma,
            observed=y,
        )
        idata = pm.sample(
            draws=draws,
            tune=tune,
            chains=chains,
            target_accept=target_accept,
            random_seed=random_seed,
            progressbar=False,
            return_inferencedata=True,
        )

    summary = az.summary(idata, var_names=["Alpha", "Beta_standardized", "sigma"])
    alpha_samples = idata.posterior["Alpha"].values.reshape(-1)
    beta_standardized_samples = idata.posterior["Beta_standardized"].values.reshape(-1)
    slope_samples, intercept_samples = _back_transform_standardized_coefficients(
        alpha_samples,
        beta_standardized_samples,
        x_mean=x_mean,
        x_sd=x_sd,
    )
    with np.errstate(divide="ignore", invalid="ignore"):
        reconstructed_sst = (y[:, None] - intercept_samples[None, :]) / slope_samples[
            None, :
        ]
    ensemble = None
    if posterior_ensemble_members > 0 and reconstructed_sst.size:
        record_seed = random_seed + sum(
            (index + 1) * ord(character)
            for index, character in enumerate(str(record_id))
        )
        rng = np.random.default_rng(record_seed)
        n_available = reconstructed_sst.shape[1]
        chosen = rng.choice(
            n_available,
            size=min(posterior_ensemble_members, n_available),
            replace=False,
        )
        ensemble = reconstructed_sst[:, chosen]
    finite_reconstructed = reconstructed_sst[np.isfinite(reconstructed_sst)]
    if finite_reconstructed.size:
        sst_q025, sst_q500, sst_q975 = np.quantile(
            finite_reconstructed, [0.025, 0.5, 0.975]
        )
    else:
        sst_q025 = sst_q500 = sst_q975 = np.nan
    divergences = 0
    if hasattr(idata, "sample_stats") and "diverging" in idata.sample_stats:
        divergences = int(idata.sample_stats["diverging"].sum().item())
    row = {
        "record_id": record_id,
        "record_class": str(clean.get("record_class", pd.Series([""])).iloc[0]),
        "site_name": str(clean.get("site_name", pd.Series([""])).iloc[0]),
        "species": str(clean.get("species", pd.Series([""])).iloc[0]),
        "proxy_variable": str(
            clean.get("proxy_variable_name", pd.Series(["Sr/Ca"])).iloc[0]
        ),
        "model": "Bayesian",
        "slope_mean": float(np.mean(slope_samples)),
        "slope_sd": float(np.std(slope_samples, ddof=1)),
        "intercept_mean": float(np.mean(intercept_samples)),
        "intercept_sd": float(np.std(intercept_samples, ddof=1)),
        "sigma_mean": float(summary.loc["sigma", "mean"]),
        "rhat_max": float(summary["r_hat"].max()),
        "ess_bulk_min": float(summary["ess_bulk"].min()),
        "ess_tail_min": float(summary["ess_tail"].min()),
        "divergences": divergences,
        "divergence_count": divergences,
        "posterior_predictive_sst_p025": float(sst_q025),
        "posterior_predictive_sst_median": float(sst_q500),
        "posterior_predictive_sst_p975": float(sst_q975),
        "n_obs": int(len(clean)),
        "n": int(len(clean)),
        "overlap_start": float(clean["year"].min()),
        "overlap_end": float(clean["year"].max()),
        "overlap_start_year": float(clean["year"].min()),
        "overlap_end_year": float(clean["year"].max()),
        "sst_mean": x_mean,
        "sst_sd": x_sd,
        "sampler_profile": BAYESIAN_SAMPLER_PROFILE,
        "draws": int(draws),
        "tune": int(tune),
        "chains": int(chains),
        "target_accept": float(target_accept),
        "random_seed": int(random_seed),
        "validation_scheme": str(
            clean.get("validation_scheme", pd.Series(["record_level_block"])).iloc[0]
        ),
        "validation_block": str(
            clean.get("validation_block", pd.Series([record_id])).iloc[0]
        ),
        "sst_source": str(clean.get("sst_source", pd.Series([ERSSTv6_SOURCE])).iloc[0]),
    }
    row.update(evaluate_bayesian_diagnostics(row))
    if ensemble is not None:
        row["_posterior_sst_ensemble"] = ensemble
        row["_posterior_sst_year"] = clean["year"].astype(float).to_numpy()
        row["_posterior_sst_month"] = clean.get(
            "sst_month", pd.Series([""] * len(clean))
        ).astype(str).to_numpy()
    return row


def run_proxy_inventory_workflow(
    project_root: Path | str,
    include_optional_serializations: bool = False,
    download_ERSSTv6: bool = False,
    proxy_root: Path | str | None = None,
    sst_path: Path | str | None = None,
    out_dir: Path | str | None = None,
    qa_dir: Path | str | None = None,
    tables_dir: Path | str | None = None,
) -> ProjectPaths:
    """Download proxy sources, build inventory, classify records, and QA."""

    paths = get_project_paths(
        project_root,
        proxy_raw_dir=proxy_root,
        proxy_processed_dir=out_dir,
        qa_dir=qa_dir,
        tables_dir=tables_dir,
        sst_path=sst_path,
    )
    ensure_workflow_directories(paths)

    manifest_parts = [
        download_proxy_source_files(
            paths,
            include_optional_serializations=include_optional_serializations,
        )
    ]
    if download_ERSSTv6:
        manifest_parts.append(download_ERSSTv6_source_file(paths))
    pd.concat(manifest_parts, ignore_index=True).to_csv(
        paths.source_manifest_csv, index=False
    )

    pickle_path = paths.proxy_raw_dir / "CoralHydro2k_Python.pkl"
    if not pickle_path.exists():
        raise FileNotFoundError(f"Missing required proxy serialization: {pickle_path}")

    timeseries_table = load_proxy_timeseries_table(pickle_path)
    inventory = build_proxy_record_inventory(timeseries_table)
    timeseries_long = build_proxy_timeseries_long(timeseries_table)

    inventory.to_csv(paths.proxy_inventory_csv, index=False)
    inventory.to_csv(paths.proxy_classification_csv, index=False)
    timeseries_long.to_csv(paths.proxy_timeseries_long_csv, index=False)
    build_proxy_inventory_qa(inventory).to_csv(paths.proxy_inventory_qa_csv, index=False)

    ersst_path = paths.ERSSTv6_sst_nc
    match_table = build_ERSSTv6_match_table(
        inventory, ersst_path if ersst_path.exists() else None
    )
    match_table.to_csv(paths.proxy_sst_match_csv, index=False)
    build_sst_match_qa(match_table).to_csv(paths.proxy_sst_match_qa_csv, index=False)

    validate_proxy_inventory_outputs(paths).to_csv(
        paths.proxy_inventory_qa_csv.parent
        / "coralhydro2k_proxy_inventory_outputs_exist_qa.csv",
        index=False,
    )

    return paths


def run_proxy_calibration_workflow(
    project_root: Path | str,
    run_bayesian: bool = True,
    bayesian_draws: int = DEFAULT_BAYESIAN_DRAWS,
    bayesian_tune: int = DEFAULT_BAYESIAN_TUNE,
    bayesian_chains: int = DEFAULT_BAYESIAN_CHAINS,
    bayesian_target_accept: float = DEFAULT_BAYESIAN_TARGET_ACCEPT,
    bayesian_random_seed: int = DEFAULT_BAYESIAN_RANDOM_SEED,
    bayesian_max_records: int | None = None,
    posterior_ensemble_members: int = DEFAULT_POSTERIOR_ENSEMBLE_MEMBERS,
    proxy_root: Path | str | None = None,
    sst_path: Path | str | None = None,
    out_dir: Path | str | None = None,
    qa_dir: Path | str | None = None,
    tables_dir: Path | str | None = None,
) -> ProjectPaths:
    """Run OLS/WLS and optional Bayesian calibration after inventory matching."""

    paths = get_project_paths(
        project_root,
        proxy_raw_dir=proxy_root,
        proxy_processed_dir=out_dir,
        qa_dir=qa_dir,
        tables_dir=tables_dir,
        sst_path=sst_path,
    )
    ensure_workflow_directories(paths)
    check_python_dependencies(include_bayesian=run_bayesian).to_csv(
        paths.proxy_calibration_qa_csv.parent
        / "coralhydro2k_python_dependency_check.csv",
        index=False,
    )
    freeze_screening_outputs(paths)
    matplotlib_cache = paths.proxy_calibration_qa_csv.parent / "matplotlib-cache"
    pytensor_cache = paths.proxy_calibration_qa_csv.parent / "pytensor-cache"
    matplotlib_cache.mkdir(parents=True, exist_ok=True)
    pytensor_cache.mkdir(parents=True, exist_ok=True)
    os.environ["MPLCONFIGDIR"] = str(matplotlib_cache)
    os.environ["PYTENSOR_FLAGS"] = f"base_compiledir={pytensor_cache}"
    ersst_path = paths.ERSSTv6_sst_nc

    if not paths.proxy_timeseries_long_csv.exists() or not paths.proxy_inventory_csv.exists():
        raise FileNotFoundError(
            "Proxy inventory outputs are missing. Run the inventory workflow first."
        )
    if not ersst_path.exists():
        pd.DataFrame(
            [
                {
                    "check": "ERSSTv6_raw_file_present",
                    "status": "blocked",
                    "detail": f"Missing ERSSTv6 raw file: {ersst_path}",
                }
            ]
        ).to_csv(paths.proxy_calibration_qa_csv, index=False)
        return paths

    timeseries_long = pd.read_csv(paths.proxy_timeseries_long_csv)
    inventory = pd.read_csv(paths.proxy_inventory_csv)
    match_table = build_ERSSTv6_match_table(inventory, ersst_path)
    match_table.to_csv(paths.proxy_sst_match_csv, index=False)
    build_sst_match_qa(match_table).to_csv(paths.proxy_sst_match_qa_csv, index=False)
    calibration_pairs, drop_accounting = extract_ERSSTv6_calibration_pairs(
        timeseries_long, match_table, ersst_path, return_accounting=True
    )
    calibration_pairs.to_csv(paths.proxy_calibration_dataset_csv, index=False)
    drop_accounting.to_csv(paths.proxy_observation_drop_accounting_csv, index=False)

    ols_rows: list[dict[str, object]] = []
    wls_rows: list[dict[str, object]] = []
    bayes_rows: list[dict[str, object]] = []
    posterior_ensembles: dict[str, dict[str, object]] = {}
    skipped_non_negative = 0
    bayesian_dependency_error = ""
    bayesian_runtime_errors: list[str] = []
    requested_bayesian = run_bayesian
    if run_bayesian:
        try:
            import arviz  # noqa: F401
            import pymc  # noqa: F401
        except ModuleNotFoundError as exc:
            bayesian_dependency_error = str(exc)
            run_bayesian = False

    bayesian_records_run = 0
    for record_id, group in calibration_pairs.groupby("record_id"):
        if len(group) < 3:
            continue
        relationship = float(group["proxy_value"].corr(group["sst_c"]))
        if not np.isfinite(relationship) or relationship >= 0:
            skipped_non_negative += 1
            continue
        ols_rows.append(fit_ols_calibration(group, record_id=record_id))
        wls = fit_wls_calibration(group, record_id=record_id)
        if wls:
            wls_rows.append(wls)
        if run_bayesian and len(group) >= 5:
            if bayesian_max_records is not None and bayesian_records_run >= bayesian_max_records:
                continue
            try:
                bayes_rows.append(
                    result := fit_bayesian_calibration(
                        group,
                        record_id=record_id,
                        draws=bayesian_draws,
                        tune=bayesian_tune,
                        chains=bayesian_chains,
                        target_accept=bayesian_target_accept,
                        random_seed=bayesian_random_seed,
                        posterior_ensemble_members=posterior_ensemble_members,
                    )
                )
                ensemble = result.pop("_posterior_sst_ensemble", None)
                ensemble_year = result.pop("_posterior_sst_year", None)
                ensemble_month = result.pop("_posterior_sst_month", None)
                bayes_rows[-1] = result
                if bool(result.get("use_for_reconstruction", False)) and ensemble is not None:
                    posterior_ensembles[record_id] = {
                        "values": ensemble,
                        "year": ensemble_year,
                        "month": ensemble_month,
                    }
                bayesian_records_run += 1
            except Exception as exc:
                bayesian_runtime_errors.append(
                    f"{record_id}: {type(exc).__name__}: {exc}"
                )

    pd.DataFrame(ols_rows, columns=FREQUENTIST_CALIBRATION_COLUMNS).to_csv(
        paths.proxy_calibration_ols_csv, index=False
    )
    pd.DataFrame(wls_rows, columns=FREQUENTIST_CALIBRATION_COLUMNS).to_csv(
        paths.proxy_calibration_wls_csv, index=False
    )
    bayesian_table_preserved = False
    bayesian_for_status = pd.DataFrame(columns=BAYESIAN_CALIBRATION_COLUMNS)
    if requested_bayesian and not bayesian_dependency_error:
        bayesian_for_status = normalize_bayesian_screening_table(
            bayesian_table=pd.DataFrame(bayes_rows, columns=BAYESIAN_CALIBRATION_COLUMNS),
            inventory=inventory,
            calibration_pairs=calibration_pairs,
        )
        bayesian_for_status.to_csv(paths.proxy_calibration_bayesian_csv, index=False)
    elif paths.proxy_calibration_bayesian_csv.exists():
        bayesian_table_preserved = True
        bayesian_for_status = normalize_bayesian_screening_table(
            bayesian_table=pd.read_csv(paths.proxy_calibration_bayesian_csv),
            inventory=inventory,
            calibration_pairs=calibration_pairs,
        )
        bayesian_for_status.to_csv(paths.proxy_calibration_bayesian_csv, index=False)
    else:
        bayesian_for_status = normalize_bayesian_screening_table(
            bayesian_table=pd.DataFrame(bayes_rows, columns=BAYESIAN_CALIBRATION_COLUMNS),
            inventory=inventory,
            calibration_pairs=calibration_pairs,
        )
        bayesian_for_status.to_csv(paths.proxy_calibration_bayesian_csv, index=False)
    status_table = build_calibration_status_table(
        inventory=inventory,
        calibration_pairs=calibration_pairs,
        ols_table=pd.DataFrame(ols_rows, columns=FREQUENTIST_CALIBRATION_COLUMNS),
        wls_table=pd.DataFrame(wls_rows, columns=FREQUENTIST_CALIBRATION_COLUMNS),
        bayesian_table=bayesian_for_status,
    )
    bayesian_for_status = synchronize_bayesian_reconstruction_flags(
        bayesian_for_status,
        status_table,
    )
    bayesian_for_status.to_csv(paths.proxy_calibration_bayesian_csv, index=False)
    status_table.to_csv(paths.proxy_calibration_status_csv, index=False)
    write_posterior_sst_outputs(paths, status_table, posterior_ensembles)
    pd.DataFrame(
        [
            {
                "check": "calibration_dataset_written",
                "status": "pass" if not calibration_pairs.empty else "blocked",
                "detail": f"Wrote {len(calibration_pairs)} Sr/Ca-ERSSTv6 paired observations.",
            },
            {
                "check": "d18o_only_direct_sst_calibration",
                "status": "pass"
                if (
                    calibration_pairs.empty
                    or not (calibration_pairs["record_class"] == "d18o_only").any()
                )
                else "fail",
                "detail": "Only Sr/Ca-bearing records are included in the calibration dataset.",
            },
            {
                "check": "negative_srca_sst_relationship_gate",
                "status": "pass" if ols_rows else "blocked",
                "detail": f"Skipped {skipped_non_negative} Sr/Ca records with non-negative or undefined Sr/Ca-SST diagnostics before model fitting.",
            },
            {
                "check": "ols_calibrations_written",
                "status": "pass" if ols_rows else "blocked",
                "detail": f"Wrote {len(ols_rows)} OLS calibration rows.",
            },
            {
                "check": "wls_calibrations_documented_uncertainty_only",
                "status": "pass",
                "detail": f"Wrote {len(wls_rows)} WLS rows only where uncertainty columns were present.",
            },
            {
                "check": "bayesian_calibrations",
                "status": "pass"
                if bayes_rows
                else (
                    "blocked_missing_dependency"
                    if bayesian_dependency_error
                    else (
                        "blocked_runtime_error"
                        if bayesian_runtime_errors
                        else "not_run"
                    )
                ),
                "detail": (
                    f"Wrote {len(bayes_rows)} Bayesian calibration rows. "
                    f"Dependency status: {bayesian_dependency_error}. "
                    f"Existing table preserved: {bayesian_table_preserved}. "
                    f"Runtime errors: {' | '.join(bayesian_runtime_errors[:5])}"
                ),
            },
            {
                "check": "calibration_status_table_written",
                "status": "pass" if paths.proxy_calibration_status_csv.exists() else "blocked",
                "detail": f"Wrote calibration status table: {paths.proxy_calibration_status_csv}",
            },
            {
                "check": "posterior_sst_reconstruction_filter",
                "status": "pass",
                "detail": f"Posterior SST ensemble was generated only for {int(status_table['use_for_reconstruction'].sum())} records passing Bayesian diagnostics and the local ERSSTv6 reconstruction screen.",
            },
            {
                "check": "validation_split_unit",
                "status": "pass"
                if not calibration_pairs.empty
                and calibration_pairs["validation_scheme"].eq("record_level_block").all()
                else "blocked",
                "detail": "Validation metadata are record-level blocks, not random row splits.",
            },
        ]
    ).to_csv(paths.proxy_calibration_qa_csv, index=False)

    return paths


def build_seawater_support_screen(project_root: Path | str) -> pd.DataFrame:
    """Document the separate role of the 2026 seawater d18O workflow."""

    paths = get_project_paths(project_root)
    rows = [
        {
            "workflow_component": "coralhydro2k_proxy_srca_sst_calibration",
            "status": "canonical_proxy_workflow",
            "source_basis": "Walter et al. 2022 NOAA/NCEI CoralHydro2k proxy database",
            "required_next_step": "Use data/raw/coralhydro2k_proxy and processed proxy inventory outputs.",
        },
        {
            "workflow_component": "coralhydro2k_seawater_d18o_salinity_context",
            "status": "supporting_context_only",
            "source_basis": "Atwood et al. 2026 CoralHydro2k Seawater d18O Database",
            "required_next_step": "Use only for d18Osw, salinity, and hydrologic context; do not treat as coral Sr/Ca proxy records.",
        },
    ]
    screen = pd.DataFrame(rows)
    paths.seawater_support_screen_csv.parent.mkdir(parents=True, exist_ok=True)
    screen.to_csv(paths.seawater_support_screen_csv, index=False)
    _write_legacy_current_source_outputs(paths)
    return screen


def _write_legacy_current_source_outputs(paths: ProjectPaths) -> None:
    if paths.proxy_inventory_csv.exists():
        inventory = pd.read_csv(paths.proxy_inventory_csv)
        counts = inventory["record_class"].value_counts().to_dict()
        paired = int(counts.get("paired_srca_d18o", 0))
        srca_only = int(counts.get("srca_only", 0))
        d18o_only = int(counts.get("d18o_only", 0))
    else:
        paired = srca_only = d18o_only = 0

    current_screen = pd.DataFrame(
        [
            {
                "workflow_component": "direct_coral_srca_sst_calibration",
                "status": "supported_by_canonical_proxy_source",
                "n_records": srca_only + paired,
                "current_source_basis": "Walter et al. 2022 NOAA/NCEI CoralHydro2k proxy database v1.0.0",
                "blocker": ""
                if srca_only + paired > 0
                else "No Sr/Ca-bearing records found in proxy inventory.",
                "required_next_step": "Download ERSSTv6, align Sr/Ca records to SST, and fit record-level calibration models.",
            },
            {
                "workflow_component": "paired_coral_srca_d18o_interpretation",
                "status": "supported_by_canonical_proxy_source",
                "n_records": paired,
                "current_source_basis": "Walter et al. 2022 NOAA/NCEI CoralHydro2k proxy database v1.0.0",
                "blocker": "",
                "required_next_step": "Use Sr/Ca for SST and preserve coral d18O for hydrologic or proxy-system interpretation.",
            },
            {
                "workflow_component": "coral_d18o_only_direct_sst_calibration",
                "status": "not_supported_by_proxy_interpretation_rules",
                "n_records": d18o_only,
                "current_source_basis": "Walter et al. 2022 NOAA/NCEI CoralHydro2k proxy database v1.0.0",
                "blocker": "Coral d18O reflects temperature and seawater d18O and is not treated as a pure SST proxy.",
                "required_next_step": "Use paired Sr/Ca, d18Osw, salinity, or isotope-enabled model constraints before separating temperature and hydrology.",
            },
            {
                "workflow_component": "seawater_d18o_salinity_relationship",
                "status": "supporting_context_only",
                "n_records": 0,
                "current_source_basis": "Atwood et al. 2026 CoralHydro2k Seawater d18O Database",
                "blocker": "",
                "required_next_step": "Use the seawater workflow only for d18Osw, salinity, and hydrologic context.",
            },
        ]
    )
    current_screen.to_csv(paths.legacy_current_source_screen_csv, index=False)

    current_qa = pd.DataFrame(
        [
            {
                "check": "canonical_source_is_proxy_database",
                "status": "pass" if paths.proxy_inventory_csv.exists() else "blocked",
                "detail": f"Canonical proxy inventory path: {paths.proxy_inventory_csv}",
            },
            {
                "check": "seawater_source_is_supporting_context",
                "status": "pass",
                "detail": "The Atwood et al. 2026 seawater database is separate supporting context, not the Sr/Ca proxy database.",
            },
            {
                "check": "d18o_direct_sst_gate",
                "status": "pass",
                "detail": "d18O-only records are not flagged for direct SST calibration.",
            },
        ]
    )
    current_qa.to_csv(paths.legacy_current_source_qa_csv, index=False)

    inventory_qa = pd.DataFrame(
        [
            {
                "check": "coral_proxy_inventory_present",
                "status": "pass" if paths.proxy_inventory_csv.exists() else "blocked",
                "detail": f"Proxy inventory path: {paths.proxy_inventory_csv}",
            },
            {
                "check": "coral_proxy_classification_present",
                "status": "pass" if paths.proxy_classification_csv.exists() else "blocked",
                "detail": f"Proxy classification path: {paths.proxy_classification_csv}",
            },
        ]
    )
    inventory_qa.to_csv(paths.legacy_coral_proxy_inventory_qa_csv, index=False)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run the CoralHydro2k proxy Sr/Ca-SST workflow."
    )
    parser.add_argument("--project-root", default=".")
    parser.add_argument(
        "--proxy-root",
        default=None,
        help="Canonical CoralHydro2k proxy raw-file directory.",
    )
    parser.add_argument(
        "--sst-path",
        default=None,
        help="Local NOAA ERSSTv6 monthly SST NetCDF path.",
    )
    parser.add_argument(
        "--out-dir",
        default=None,
        help="Processed proxy workflow output directory.",
    )
    parser.add_argument(
        "--qa-dir",
        default=None,
        help="QA log output directory.",
    )
    parser.add_argument(
        "--tables-dir",
        default=None,
        help="Final table output directory.",
    )
    parser.add_argument(
        "--include-optional-serializations",
        action="store_true",
        help="Also download official R and MATLAB serializations.",
    )
    parser.add_argument(
        "--download-ERSSTv6",
        action="store_true",
        help="Download the full NOAA ERSSTv6 monthly SST NetCDF file.",
    )
    parser.add_argument(
        "--fit-calibrations",
        action="store_true",
        help="Extract ERSSTv6 pairs and fit OLS/WLS calibrations.",
    )
    parser.add_argument(
        "--run-bayesian",
        action="store_true",
        default=None,
        help="Run PyMC Bayesian calibrations after OLS/WLS.",
    )
    parser.add_argument(
        "--skip-bayesian",
        action="store_false",
        dest="run_bayesian",
        help="Skip Bayesian calibrations even when fitting calibrations.",
    )
    parser.add_argument("--bayesian-draws", type=int, default=DEFAULT_BAYESIAN_DRAWS)
    parser.add_argument("--bayesian-tune", type=int, default=DEFAULT_BAYESIAN_TUNE)
    parser.add_argument("--bayesian-chains", type=int, default=DEFAULT_BAYESIAN_CHAINS)
    parser.add_argument(
        "--bayesian-target-accept",
        type=float,
        default=DEFAULT_BAYESIAN_TARGET_ACCEPT,
    )
    parser.add_argument(
        "--bayesian-random-seed",
        type=int,
        default=DEFAULT_BAYESIAN_RANDOM_SEED,
    )
    parser.add_argument("--bayesian-max-records", type=int, default=None)
    parser.add_argument(
        "--posterior-ensemble-members",
        type=int,
        default=DEFAULT_POSTERIOR_ENSEMBLE_MEMBERS,
    )
    parser.add_argument(
        "--write-publication-outputs",
        action="store_true",
        help="Write final publication summary table, figure, HTML report, and QA log from completed calibration outputs.",
    )
    args = parser.parse_args()

    paths = run_proxy_inventory_workflow(
        args.project_root,
        include_optional_serializations=args.include_optional_serializations,
        download_ERSSTv6=args.download_ERSSTv6,
        proxy_root=args.proxy_root,
        sst_path=args.sst_path,
        out_dir=args.out_dir,
        qa_dir=args.qa_dir,
        tables_dir=args.tables_dir,
    )
    build_seawater_support_screen(args.project_root)
    fit_calibrations = args.fit_calibrations or bool(args.sst_path)
    run_bayesian = True if args.run_bayesian is None else bool(args.run_bayesian)
    if fit_calibrations:
        run_proxy_calibration_workflow(
            args.project_root,
            run_bayesian=run_bayesian,
            bayesian_draws=args.bayesian_draws,
            bayesian_tune=args.bayesian_tune,
            bayesian_chains=args.bayesian_chains,
            bayesian_target_accept=args.bayesian_target_accept,
            bayesian_random_seed=args.bayesian_random_seed,
            bayesian_max_records=args.bayesian_max_records,
            posterior_ensemble_members=args.posterior_ensemble_members,
            proxy_root=args.proxy_root,
            sst_path=args.sst_path,
            out_dir=args.out_dir,
            qa_dir=args.qa_dir,
            tables_dir=args.tables_dir,
        )
    publication_paths = None
    if args.write_publication_outputs:
        publication_paths = write_publication_quality_outputs(
            args.project_root,
            out_dir=args.out_dir,
            qa_dir=args.qa_dir,
            tables_dir=args.tables_dir,
        )

    print(f"Wrote {paths.source_manifest_csv}")
    print(f"Wrote {paths.proxy_inventory_csv}")
    print(f"Wrote {paths.proxy_classification_csv}")
    print(f"Wrote {paths.proxy_inventory_qa_csv}")
    print(f"Wrote {paths.proxy_sst_match_csv}")
    print(f"Wrote {paths.proxy_sst_match_qa_csv}")
    if fit_calibrations:
        print(f"Wrote {paths.proxy_calibration_dataset_csv}")
        print(f"Wrote {paths.proxy_calibration_ols_csv}")
        print(f"Wrote {paths.proxy_calibration_wls_csv}")
        print(f"Wrote {paths.proxy_calibration_bayesian_csv}")
        print(f"Wrote {paths.proxy_calibration_status_csv}")
        print(f"Wrote {paths.proxy_posterior_sst_ensemble_nc}")
        print(f"Wrote {paths.proxy_reconstruction_summary_csv}")
        print(f"Wrote {paths.proxy_posterior_sst_examples_png}")
        print(f"Wrote {paths.proxy_calibration_qa_csv}")
    if publication_paths:
        print(f"Wrote {publication_paths.proxy_publication_summary_csv}")
        print(f"Wrote {publication_paths.proxy_publication_summary_png}")
        print(f"Wrote {publication_paths.proxy_publication_summary_pdf}")
        print(f"Wrote {publication_paths.proxy_final_report_html}")
        print(f"Wrote {publication_paths.proxy_publication_qa_csv}")


if __name__ == "__main__":
    main()
