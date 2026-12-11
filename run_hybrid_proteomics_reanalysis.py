#!/usr/bin/env python3
"""Run the auditable hybrid reanalysis for the 3dSD subcellular proteome.

The workflow intentionally combines project-specific choices with the total-
proteomics skill defaults requested for this reanalysis:

1. Read the first worksheet from each of the three explicitly named XLSX files.
2. Keep all four NS and four 3dSD samples; samples are never auto-excluded.
3. Convert zero, negative, infinite, and non-numeric intensity values to NA.
4. Remove rows carrying recognized low-quality boolean flags, when present.
5. Retain proteins observed in at least two samples in *each* group.
6. Log2 transform; use no normalization for Nuc and fixed log2 median
   centering for Cyto/Mem. A median-centered Nuc matrix is exported for QC
   only and is never used for inference.
7. Impute each sample with a left-shifted Gaussian centered at mean-1.8 SD,
   width 0.3 SD, with a deterministic random seed of 1.
8. Use an independent Student two-sample t-test (equal_var=True) as the main
   test and Welch's t-test as a sensitivity analysis. The effect direction is
   3dSD minus NS. BH-FDR is calculated for every fraction.

The script writes data tables for downstream R plotting. It does not remove
samples, make final publication figures, merge protein rows by gene symbol,
or modify the input workbooks.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import sys
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Any, Iterable

import numpy as np
import pandas as pd
from scipy import __version__ as scipy_version
from scipy.stats import ttest_ind


MIN_VALID_PER_GROUP = 2
IMPUTATION_DOWNSHIFT = 1.8
IMPUTATION_WIDTH = 0.3
IMPUTATION_SEED = 1
LOG2FC_CUTOFF = 0.3
P_CUTOFF = 0.05
FDR_CUTOFF = 0.05

TARGETS = {
    "TDP43": "TARDBP",
    "U2AF2": "U2AF2",
    "eIF4A3": "EIF4A3",
}

# These are boolean/marker-style quality columns. Numeric Q-value/FDR columns
# are deliberately not thresholded without a user-specified cutoff.
LOW_QUALITY_FLAG_KEYS = {
    "potentialcontaminant",
    "contaminant",
    "iscontaminant",
    "reverse",
    "isreverse",
    "decoy",
    "isdecoy",
    "onlyidentifiedbysite",
    "onlyidentifiedbysites",
}


@dataclass(frozen=True)
class FractionSpec:
    name: str
    input_filename: str
    normalization_method: str
    original_to_standard: dict[str, str]


@dataclass
class FractionResult:
    spec: FractionSpec
    provenance: dict[str, Any]
    sheet_name: str
    detected_quality_flag_columns: list[str]
    sample_metadata: pd.DataFrame
    sample_qc: pd.DataFrame
    column_mapping: pd.DataFrame
    filtering_summary: pd.DataFrame
    missingness_summary: pd.DataFrame
    normalization_summary: pd.DataFrame
    imputation_summary: pd.DataFrame
    student_results: pd.DataFrame
    welch_results: pd.DataFrame
    target_audit: pd.DataFrame
    pca_scores: pd.DataFrame
    validation_checks: list[dict[str, Any]]


def fraction_specs() -> list[FractionSpec]:
    """Return the fixed and fully explicit input/sample mappings."""
    return [
        FractionSpec(
            name="Nuc",
            input_filename="20220213_faims_cjy_nuc_Proteins quantification.xlsx",
            normalization_method="none",
            original_to_standard={
                "Abundance-ns_1": "Nuc_NS_1",
                "Abundance-ns_2": "Nuc_NS_2",
                "Abundance-ns_3": "Nuc_NS_3",
                "Abundance-ns_4": "Nuc_NS_4",
                "Abundance_sd_1": "Nuc_3dSD_1",
                "Abundance_sd_2": "Nuc_3dSD_2",
                "Abundance_sd_3": "Nuc_3dSD_3",
                "Abundance_sd_4": "Nuc_3dSD_4",
            },
        ),
        FractionSpec(
            name="Cyto",
            input_filename="20220213_faims_cjy_cyto_Proteins quantification.xlsx",
            normalization_method="median_centering",
            original_to_standard={
                "Abundance_ns_1": "Cyto_NS_1",
                "Abundance_ns_2": "Cyto_NS_2",
                "Abundance_ns_3": "Cyto_NS_3",
                "Abundance_ns_4": "Cyto_NS_4",
                "Abundance_sd_1": "Cyto_3dSD_1",
                "Abundance_sd_2": "Cyto_3dSD_2",
                "Abundance_sd_3": "Cyto_3dSD_3",
                "Abundance_sd_4": "Cyto_3dSD_4",
            },
        ),
        FractionSpec(
            name="Mem",
            input_filename="20220213_faims_cjy_mem_Proteing quantification.xlsx",
            normalization_method="median_centering",
            original_to_standard={
                "Abundance-ns_1": "Mem_NS_1",
                "Abundance-ns_2": "Mem_NS_2",
                "Abundance-ns_3": "Mem_NS_3",
                "Abundance-ns_4": "Mem_NS_4",
                "Abundance_sd_1": "Mem_3dSD_1",
                "Abundance_sd_2": "Mem_3dSD_2",
                "Abundance_sd_3": "Mem_3dSD_3",
                "Abundance_sd_4": "Mem_3dSD_4",
            },
        ),
    ]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run the 3-fraction hybrid 3dSD proteomics reanalysis."
    )
    parser.add_argument(
        "--project-root",
        required=True,
        type=Path,
        help="Directory containing the three original XLSX files.",
    )
    parser.add_argument(
        "--output-dir",
        required=True,
        type=Path,
        help=(
            "Output directory. A relative path is resolved under --project-root; "
            "an absolute path is used as supplied."
        ),
    )
    return parser.parse_args()


def sha256_file(path: Path, chunk_size: int = 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(chunk_size), b""):
            digest.update(chunk)
    return digest.hexdigest()


def file_provenance(path: Path) -> dict[str, Any]:
    stat = path.stat()
    return {
        "path": str(path),
        "filename": path.name,
        "size_bytes": int(stat.st_size),
        "mtime": datetime.fromtimestamp(stat.st_mtime).astimezone().isoformat(),
        "sha256": sha256_file(path),
    }


def canonical_column_name(value: Any) -> str:
    return "".join(character for character in str(value).lower() if character.isalnum())


def is_truthy_quality_flag(value: Any) -> bool:
    if pd.isna(value):
        return False
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, (int, float, np.integer, np.floating)):
        return bool(value != 0)
    token = str(value).strip().lower()
    if token in {"", "-", "0", "0.0", "false", "f", "no", "n", "none", "na", "nan"}:
        return False
    return True


def identify_low_quality_rows(
    data: pd.DataFrame,
) -> tuple[pd.Series, pd.Series, list[str]]:
    detected_columns = [
        column
        for column in data.columns
        if canonical_column_name(column) in LOW_QUALITY_FLAG_KEYS
    ]
    flagged = pd.Series(False, index=data.index, dtype=bool)
    reasons = pd.Series("", index=data.index, dtype="string")

    for column in detected_columns:
        current = data[column].map(is_truthy_quality_flag).astype(bool)
        flagged |= current
        for row_index in data.index[current]:
            entry = f"{column}={data.at[row_index, column]}"
            prior = reasons.at[row_index]
            reasons.at[row_index] = entry if not prior else f"{prior}; {entry}"

    reasons = reasons.mask(~flagged, "")
    return flagged, reasons, detected_columns


def extract_gene_from_description(description: pd.Series) -> pd.Series:
    gene = (
        description.astype("string")
        .str.extract(r"(?:^|\s)GN=([A-Za-z0-9_.-]+)", expand=False)
        .str.upper()
    )
    return gene.astype("string")


def build_sample_metadata(spec: FractionSpec) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    for sample_order, (original, standard) in enumerate(
        spec.original_to_standard.items(), start=1
    ):
        group = "NS" if "_NS_" in standard else "3dSD"
        replicate = int(standard.rsplit("_", maxsplit=1)[1])
        rows.append(
            {
                "sample": standard,
                "group": group,
                "replicate": replicate,
                "sample_order": sample_order,
                "original_intensity_column": original,
                "fraction": spec.name,
                "normalization_method": spec.normalization_method,
                "included_in_analysis": True,
                "sample_auto_exclusion_allowed": False,
            }
        )
    return pd.DataFrame(rows)


def clean_intensities(
    data: pd.DataFrame, spec: FractionSpec
) -> pd.DataFrame:
    original_columns = list(spec.original_to_standard)
    numeric = data[original_columns].apply(pd.to_numeric, errors="coerce")
    valid = np.isfinite(numeric) & numeric.gt(0)
    cleaned = numeric.where(valid)
    return cleaned.rename(columns=spec.original_to_standard).astype(float)


def median_center_log2(
    log2_matrix: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.Series, float, pd.Series]:
    sample_medians = log2_matrix.median(axis=0, skipna=True)
    if sample_medians.isna().any():
        missing_samples = sample_medians.index[sample_medians.isna()].tolist()
        raise ValueError(
            "Cannot calculate median-centering for sample(s) without observed values: "
            f"{missing_samples}"
        )
    global_median = float(sample_medians.median())
    log2_shifts = global_median - sample_medians
    candidate = log2_matrix.add(log2_shifts, axis=1)
    return candidate, sample_medians, global_median, log2_shifts


def left_shifted_gaussian_impute(
    matrix: pd.DataFrame,
    downshift: float = IMPUTATION_DOWNSHIFT,
    width: float = IMPUTATION_WIDTH,
    seed: int = IMPUTATION_SEED,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    rng = np.random.default_rng(seed)
    imputed = matrix.copy().astype(float)
    imputed_mask = matrix.isna()
    summaries: list[dict[str, Any]] = []

    for column in matrix.columns:
        observed = matrix[column].dropna().astype(float)
        if len(observed) < 2:
            raise ValueError(
                f"Sample {column!r} has fewer than two observed retained proteins; "
                "left-shifted Gaussian parameters cannot be estimated. No sample "
                "was removed."
            )

        observed_mean = float(observed.mean())
        observed_sd = float(observed.std(ddof=1))
        if not np.isfinite(observed_sd) or observed_sd <= 0:
            raise ValueError(
                f"Non-positive or non-finite observed SD for sample {column!r}; "
                "left-shifted Gaussian imputation would be degenerate."
            )

        location = observed_mean - downshift * observed_sd
        scale = width * observed_sd
        missing = imputed_mask[column]
        n_missing = int(missing.sum())

        if n_missing:
            if scale > 0:
                values = rng.normal(location, scale, size=n_missing)
            else:
                values = np.repeat(location, n_missing)
            imputed.loc[missing, column] = values

        summaries.append(
            {
                "sample": column,
                "observed_n_before_imputation": int(observed.size),
                "missing_n_before_imputation": n_missing,
                "percent_imputed": 100.0 * n_missing / len(matrix),
                "method": "left_shifted_gaussian",
                "observed_mean_log2": observed_mean,
                "observed_sd_log2": observed_sd,
                "imputation_center_mean_minus_1.8SD": location,
                "imputation_width_0.3SD": scale,
                "downshift": downshift,
                "width": width,
                "random_seed": seed,
            }
        )

    if imputed.isna().any().any():
        raise ValueError("Imputed analysis matrix still contains missing values.")

    return imputed, imputed_mask, pd.DataFrame(summaries)


def benjamini_hochberg(p_values: Iterable[float]) -> np.ndarray:
    values = np.asarray(list(p_values), dtype=float)
    adjusted = np.full(values.shape, np.nan, dtype=float)
    valid_positions = np.flatnonzero(np.isfinite(values))
    if valid_positions.size == 0:
        return adjusted

    valid = values[valid_positions]
    order = np.argsort(valid, kind="mergesort")
    ranked = valid[order]
    n_tests = ranked.size
    raw_adjusted = ranked * n_tests / np.arange(1, n_tests + 1)
    monotone = np.minimum.accumulate(raw_adjusted[::-1])[::-1]
    monotone = np.clip(monotone, 0.0, 1.0)

    reordered = np.empty_like(monotone)
    reordered[order] = monotone
    adjusted[valid_positions] = reordered
    return adjusted


def significance_labels(
    log2fc: np.ndarray, significance_value: np.ndarray, cutoff: float
) -> np.ndarray:
    significant = np.isfinite(significance_value) & (significance_value < cutoff)
    up = significant & (log2fc >= LOG2FC_CUTOFF)
    down = significant & (log2fc <= -LOG2FC_CUTOFF)
    return np.select(
        [up, down],
        ["Upregulated", "Downregulated"],
        default="Not significant",
    )


def differential_tests(
    imputed: pd.DataFrame,
    annotations: pd.DataFrame,
    observed_ns: pd.Series,
    observed_sd: pd.Series,
    imputed_mask: pd.DataFrame,
    fraction: str,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    ns_columns = [column for column in imputed.columns if "_NS_" in column]
    sd_columns = [column for column in imputed.columns if "_3dSD_" in column]
    ns_values = imputed[ns_columns].to_numpy(dtype=float)
    sd_values = imputed[sd_columns].to_numpy(dtype=float)

    mean_ns = np.mean(ns_values, axis=1)
    mean_sd = np.mean(sd_values, axis=1)
    log2fc = mean_sd - mean_ns

    student = ttest_ind(
        sd_values,
        ns_values,
        axis=1,
        equal_var=True,
        nan_policy="omit",
    )
    student_p = np.asarray(student.pvalue, dtype=float)
    student_fdr = benjamini_hochberg(student_p)
    student_raw_labels = significance_labels(log2fc, student_p, P_CUTOFF)
    student_fdr_labels = significance_labels(log2fc, student_fdr, FDR_CUTOFF)

    common = annotations.reset_index(drop=True).copy()
    if "Fraction" in common.columns:
        common["Fraction"] = fraction
        common = common[["Fraction"] + [c for c in common.columns if c != "Fraction"]]
    else:
        common.insert(0, "Fraction", fraction)
    common["NS_Mean_log2"] = mean_ns
    common["3dSD_Mean_log2"] = mean_sd
    common["log2FC_3dSD_vs_NS"] = log2fc
    common["NS_observed_n_before_imputation"] = observed_ns.to_numpy(dtype=int)
    common["3dSD_observed_n_before_imputation"] = observed_sd.to_numpy(dtype=int)
    common["Imputed_fraction_all_8_samples"] = imputed_mask.mean(axis=1).to_numpy(float)

    student_results = common.copy()
    student_results["Student_t_statistic_equal_var"] = np.asarray(
        student.statistic, dtype=float
    )
    student_results["Student_raw_P_exploratory"] = student_p
    student_results["Student_BH_FDR"] = student_fdr
    student_results["DEP_exploratory_rawP"] = student_raw_labels != "Not significant"
    student_results["DEP_direction_exploratory_rawP"] = student_raw_labels
    student_results["DEP_confirmatory_FDR"] = student_fdr_labels != "Not significant"
    student_results["DEP_direction_confirmatory_FDR"] = student_fdr_labels
    student_results["Exploratory_DEP_rule"] = (
        "abs(log2FC_3dSD_vs_NS)>=0.3 AND Student_raw_P_exploratory<0.05"
    )
    student_results["Confirmatory_DEP_rule"] = (
        "abs(log2FC_3dSD_vs_NS)>=0.3 AND Student_BH_FDR<0.05"
    )

    welch = ttest_ind(
        sd_values,
        ns_values,
        axis=1,
        equal_var=False,
        nan_policy="omit",
    )
    welch_p = np.asarray(welch.pvalue, dtype=float)
    welch_fdr = benjamini_hochberg(welch_p)
    welch_raw_labels = significance_labels(log2fc, welch_p, P_CUTOFF)
    welch_fdr_labels = significance_labels(log2fc, welch_fdr, FDR_CUTOFF)

    welch_results = common.copy()
    welch_results["Welch_t_statistic"] = np.asarray(welch.statistic, dtype=float)
    welch_results["Welch_raw_P_sensitivity"] = welch_p
    welch_results["Welch_BH_FDR_sensitivity"] = welch_fdr
    welch_results["DEP_sensitivity_rawP"] = welch_raw_labels != "Not significant"
    welch_results["DEP_direction_sensitivity_rawP"] = welch_raw_labels
    welch_results["DEP_sensitivity_FDR"] = welch_fdr_labels != "Not significant"
    welch_results["DEP_direction_sensitivity_FDR"] = welch_fdr_labels

    return student_results, welch_results


def run_center_only_pca(
    imputed_matrix: pd.DataFrame, sample_metadata: pd.DataFrame
) -> tuple[pd.DataFrame, pd.DataFrame]:
    # Rows become samples, columns are all retained proteins. No variance
    # filtering and no unit-variance scaling are applied.
    sample_by_protein = imputed_matrix.T.to_numpy(dtype=float)
    centered = sample_by_protein - sample_by_protein.mean(axis=0, keepdims=True)
    u, singular_values, _ = np.linalg.svd(centered, full_matrices=False)
    n_components = min(centered.shape[0] - 1, centered.shape[1])
    if n_components < 1:
        raise ValueError("PCA requires at least two samples and one retained protein.")

    singular_values = singular_values[:n_components]
    scores_array = u[:, :n_components] * singular_values
    explained_variance = singular_values**2 / (centered.shape[0] - 1)
    total_variance = float(explained_variance.sum())
    explained_ratio = (
        explained_variance / total_variance
        if total_variance > 0
        else np.zeros_like(explained_variance)
    )

    score_columns = [f"PC{index}" for index in range(1, n_components + 1)]
    scores = sample_metadata[
        ["sample", "group", "replicate", "sample_order", "fraction"]
    ].reset_index(drop=True)
    scores = pd.concat(
        [scores, pd.DataFrame(scores_array, columns=score_columns)], axis=1
    )

    explained = pd.DataFrame(
        {
            "PC": score_columns,
            "Explained_variance": explained_variance,
            "Explained_variance_ratio": explained_ratio,
            "Explained_variance_percent": explained_ratio * 100.0,
            "PCA_input": "analysis-used imputed matrix; all retained proteins",
            "PCA_scaling": "center_only_no_unit_variance_scaling",
        }
    )
    return scores, explained


def with_annotations(
    annotations: pd.DataFrame, matrix: pd.DataFrame
) -> pd.DataFrame:
    return pd.concat(
        [annotations.reset_index(drop=True), matrix.reset_index(drop=True)], axis=1
    )


def write_csv(
    data: pd.DataFrame,
    path: Path,
    *,
    index: bool = False,
    index_label: str | None = None,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    data.to_csv(
        path,
        index=index,
        index_label=index_label,
        encoding="utf-8-sig",
    )


def make_target_audit(
    missingness_summary: pd.DataFrame,
    student_results: pd.DataFrame,
    cleaned_all: pd.DataFrame,
    imputed_retained: pd.DataFrame,
    retained_index: pd.Index,
    fraction: str,
) -> pd.DataFrame:
    statistical_columns = [
        "Row_ID",
        "NS_Mean_log2",
        "3dSD_Mean_log2",
        "log2FC_3dSD_vs_NS",
        "Student_t_statistic_equal_var",
        "Student_raw_P_exploratory",
        "Student_BH_FDR",
        "DEP_exploratory_rawP",
        "DEP_direction_exploratory_rawP",
        "DEP_confirmatory_FDR",
        "DEP_direction_confirmatory_FDR",
    ]
    audit_base = missingness_summary.merge(
        student_results[statistical_columns], on="Row_ID", how="left"
    )

    for sample in cleaned_all.columns:
        audit_base[f"Raw_cleaned_{sample}"] = cleaned_all[sample].to_numpy()

    imputed_all = pd.DataFrame(
        np.nan,
        index=cleaned_all.index,
        columns=cleaned_all.columns,
        dtype=float,
    )
    imputed_all.loc[retained_index, :] = imputed_retained.to_numpy(dtype=float)
    for sample in imputed_all.columns:
        audit_base[f"Analysis_imputed_{sample}"] = imputed_all[sample].to_numpy()

    audited_rows: list[pd.DataFrame] = []
    for requested_target, canonical_gene in TARGETS.items():
        target_mask = (
            audit_base["Gene"].astype("string").eq(canonical_gene).fillna(False)
        )
        matched = audit_base.loc[target_mask].copy()
        if matched.empty:
            placeholder = {column: pd.NA for column in audit_base.columns}
            placeholder.update(
                {
                    "Fraction": fraction,
                    "Gene": canonical_gene,
                    "Target_found_in_input": False,
                    "Target_audit_status": "canonical_gene_not_found_in_input",
                    "Requested_target": requested_target,
                    "Canonical_gene": canonical_gene,
                }
            )
            matched = pd.DataFrame([placeholder])
        else:
            matched["Target_found_in_input"] = True
            matched["Target_audit_status"] = np.where(
                matched["Retained_for_analysis"],
                "found_and_retained_for_analysis",
                "found_but_filtered_before_analysis",
            )
            matched["Requested_target"] = requested_target
            matched["Canonical_gene"] = canonical_gene
        audited_rows.append(matched)

    audit = pd.concat(audited_rows, ignore_index=True, sort=False)
    leading = [
        "Fraction",
        "Requested_target",
        "Canonical_gene",
        "Target_found_in_input",
        "Target_audit_status",
        "Row_ID",
        "Accession",
        "Description",
        "Gene",
    ]
    remaining = [column for column in audit.columns if column not in leading]
    return audit[leading + remaining]


def validation_record(
    fraction: str,
    item: str,
    expected: Any,
    observed: Any,
    passed: bool,
    notes: str = "",
) -> dict[str, Any]:
    return {
        "item_type": "semantic_check",
        "fraction": fraction,
        "item": item,
        "expected": expected,
        "observed": observed,
        "status": "PASS" if passed else "FAIL",
        "relative_path": "",
        "size_bytes": pd.NA,
        "sha256": "",
        "notes": notes,
    }


def process_fraction(
    project_root: Path, output_dir: Path, spec: FractionSpec
) -> FractionResult:
    input_path = project_root / spec.input_filename
    if not input_path.is_file():
        raise FileNotFoundError(f"Required {spec.name} input file not found: {input_path}")

    provenance = file_provenance(input_path)
    fraction_dir = output_dir / spec.name
    fraction_dir.mkdir(parents=True, exist_ok=True)

    with pd.ExcelFile(input_path) as workbook:
        if not workbook.sheet_names:
            raise ValueError(f"Workbook has no worksheets: {input_path}")
        sheet_name = workbook.sheet_names[0]
        data = pd.read_excel(workbook, sheet_name=0)

    required_columns = {"Accession", "Description", *spec.original_to_standard}
    missing_columns = sorted(required_columns.difference(data.columns))
    if missing_columns:
        raise ValueError(
            f"{spec.name}: required columns are absent from first sheet "
            f"{sheet_name!r}: {missing_columns}"
        )

    data = data.reset_index(drop=True)
    row_ids = pd.Series(
        [f"{spec.name}_{index + 1:06d}" for index in range(len(data))],
        index=data.index,
        dtype="string",
    )
    genes = extract_gene_from_description(data["Description"])
    low_quality, low_quality_reason, flag_columns = identify_low_quality_rows(data)
    cleaned_all = clean_intensities(data, spec)

    sample_metadata = build_sample_metadata(spec)
    standard_columns = sample_metadata["sample"].tolist()
    ns_columns = sample_metadata.loc[
        sample_metadata["group"].eq("NS"), "sample"
    ].tolist()
    sd_columns = sample_metadata.loc[
        sample_metadata["group"].eq("3dSD"), "sample"
    ].tolist()

    observed_ns_all = cleaned_all[ns_columns].notna().sum(axis=1)
    observed_sd_all = cleaned_all[sd_columns].notna().sum(axis=1)
    retained = (
        ~low_quality
        & observed_ns_all.ge(MIN_VALID_PER_GROUP)
        & observed_sd_all.ge(MIN_VALID_PER_GROUP)
    )

    filter_reason = pd.Series("retained", index=data.index, dtype="string")
    filter_reason.loc[low_quality] = "low_quality_flag"
    filter_reason.loc[
        ~low_quality
        & observed_ns_all.lt(MIN_VALID_PER_GROUP)
        & observed_sd_all.lt(MIN_VALID_PER_GROUP)
    ] = "fewer_than_2_observed_in_both_groups"
    filter_reason.loc[
        ~low_quality
        & observed_ns_all.lt(MIN_VALID_PER_GROUP)
        & observed_sd_all.ge(MIN_VALID_PER_GROUP)
    ] = "fewer_than_2_observed_in_NS"
    filter_reason.loc[
        ~low_quality
        & observed_ns_all.ge(MIN_VALID_PER_GROUP)
        & observed_sd_all.lt(MIN_VALID_PER_GROUP)
    ] = "fewer_than_2_observed_in_3dSD"

    annotations_all = pd.DataFrame(
        {
            "Row_ID": row_ids,
            "Accession": data["Accession"],
            "Description": data["Description"],
            "Gene": genes,
            "Fraction": spec.name,
        },
        index=data.index,
    )
    missingness_summary = annotations_all.copy()
    missingness_summary["NS_observed_n"] = observed_ns_all
    missingness_summary["3dSD_observed_n"] = observed_sd_all
    missingness_summary["Total_observed_n"] = cleaned_all.notna().sum(axis=1)
    missingness_summary["Total_missing_rate_percent"] = (
        cleaned_all.isna().mean(axis=1) * 100.0
    )
    missingness_summary["Low_quality_flagged"] = low_quality
    missingness_summary["Low_quality_flag_reason"] = low_quality_reason
    missingness_summary["Retained_for_analysis"] = retained
    missingness_summary["Missingness_mode"] = "abundance_change"
    missingness_summary["Filter_reason"] = filter_reason

    retained_index = data.index[retained]
    if len(retained_index) == 0:
        raise ValueError(f"{spec.name}: no proteins remain after filtering.")

    annotations = annotations_all.loc[retained_index].copy()
    cleaned_filtered = cleaned_all.loc[retained_index].copy()
    observed_ns = observed_ns_all.loc[retained_index]
    observed_sd = observed_sd_all.loc[retained_index]

    log2_before = np.log2(cleaned_filtered)
    median_candidate, medians_before, global_median, candidate_shifts = (
        median_center_log2(log2_before)
    )
    if spec.normalization_method == "none":
        analysis_before_imputation = log2_before.copy()
        analysis_shifts = pd.Series(0.0, index=standard_columns)
        normalization_decision = (
            "No normalization used for Nuc statistics; median-centered candidate "
            "exported for QC only."
        )
    elif spec.normalization_method == "median_centering":
        analysis_before_imputation = median_candidate.copy()
        analysis_shifts = candidate_shifts.copy()
        normalization_decision = (
            "Fixed ZIP-QC log2 median centering used for statistical analysis."
        )
    else:
        raise ValueError(
            f"Unsupported normalization method for {spec.name}: "
            f"{spec.normalization_method}"
        )

    imputed, imputed_mask, imputation_summary = left_shifted_gaussian_impute(
        analysis_before_imputation
    )
    imputation_summary.insert(1, "group", sample_metadata["group"].to_numpy())
    imputation_summary.insert(2, "fraction", spec.name)

    student_results, welch_results = differential_tests(
        imputed=imputed,
        annotations=annotations,
        observed_ns=observed_ns,
        observed_sd=observed_sd,
        imputed_mask=imputed_mask,
        fraction=spec.name,
    )

    correlation_before = log2_before.corr(method="pearson", min_periods=2)
    correlation_analysis = analysis_before_imputation.corr(
        method="pearson", min_periods=2
    )
    correlation_imputed = imputed.corr(method="pearson")
    pca_scores, pca_explained = run_center_only_pca(imputed, sample_metadata)

    missing_raw_all = cleaned_all.isna().mean(axis=0) * 100.0
    missing_after_filter = cleaned_filtered.isna().mean(axis=0) * 100.0
    medians_candidate = median_candidate.median(axis=0, skipna=True)
    medians_analysis = analysis_before_imputation.median(axis=0, skipna=True)
    sample_qc = sample_metadata.copy()
    sample_qc["median_before"] = medians_before.reindex(standard_columns).to_numpy()
    sample_qc["median_candidate_after"] = medians_candidate.reindex(
        standard_columns
    ).to_numpy()
    sample_qc["median_analysis_used"] = medians_analysis.reindex(
        standard_columns
    ).to_numpy()
    sample_qc["missing_rate_raw_all_rows"] = missing_raw_all.reindex(
        standard_columns
    ).to_numpy()
    sample_qc["missing_rate_after_filter"] = missing_after_filter.reindex(
        standard_columns
    ).to_numpy()
    sample_qc["normalization_factor"] = np.power(
        2.0, analysis_shifts.reindex(standard_columns).to_numpy(dtype=float)
    )
    sample_qc["log2_shift"] = analysis_shifts.reindex(standard_columns).to_numpy()
    sample_qc["candidate_log2_shift"] = candidate_shifts.reindex(
        standard_columns
    ).to_numpy()
    sample_qc["normalization_changes_missingness"] = False

    normalization_summary = sample_qc[
        [
            "sample",
            "group",
            "fraction",
            "normalization_method",
            "median_before",
            "median_candidate_after",
            "median_analysis_used",
            "missing_rate_raw_all_rows",
            "missing_rate_after_filter",
            "normalization_factor",
            "log2_shift",
            "candidate_log2_shift",
            "normalization_changes_missingness",
        ]
    ].copy()
    normalization_summary.insert(4, "intensity_type", "abundance_matrix")
    normalization_summary["decision_reason"] = normalization_decision
    normalization_summary["candidate_global_median"] = global_median

    column_mapping = sample_metadata[
        [
            "fraction",
            "sample_order",
            "group",
            "replicate",
            "original_intensity_column",
            "sample",
            "normalization_method",
            "included_in_analysis",
        ]
    ].rename(columns={"sample": "standardized_sample"})
    column_mapping.insert(1, "input_filename", spec.input_filename)
    column_mapping.insert(2, "worksheet", sheet_name)

    filtering_summary = pd.DataFrame(
        [
            {
                "Fraction": spec.name,
                "Input_rows": len(data),
                "Low_quality_flagged_rows": int(low_quality.sum()),
                "Rows_after_low_quality_filter": int((~low_quality).sum()),
                "Rows_retained_after_each_group_min_2_filter": int(retained.sum()),
                "Rows_filtered_for_missingness": int((~low_quality & ~retained).sum()),
                "Invalid_zero_negative_inf_or_nonnumeric_values": int(
                    cleaned_all.isna().sum().sum()
                ),
                "Minimum_observed_per_group": MIN_VALID_PER_GROUP,
                "Missingness_filter_logic": "NS>=2 AND 3dSD>=2",
                "Samples_input": len(standard_columns),
                "Samples_retained": len(standard_columns),
                "Samples_auto_removed": 0,
                "Detected_low_quality_flag_columns": ";".join(flag_columns),
            }
        ]
    )

    target_audit = make_target_audit(
        missingness_summary=missingness_summary,
        student_results=student_results,
        cleaned_all=cleaned_all,
        imputed_retained=imputed,
        retained_index=retained_index,
        fraction=spec.name,
    )

    write_csv(sample_metadata, fraction_dir / "sample_metadata.csv")
    write_csv(sample_qc, fraction_dir / "sample_qc_summary.csv")
    write_csv(column_mapping, fraction_dir / "column_mapping_report.csv")
    write_csv(filtering_summary, fraction_dir / "filtering_summary.csv")
    write_csv(missingness_summary, fraction_dir / "missingness_summary.csv")
    write_csv(normalization_summary, fraction_dir / "normalization_summary.csv")
    write_csv(imputation_summary, fraction_dir / "imputation_summary.csv")

    write_csv(
        with_annotations(annotations, log2_before),
        fraction_dir / "log2_protein_matrix_before_normalization.csv",
    )
    write_csv(
        with_annotations(annotations, median_candidate),
        fraction_dir / "log2_median_normalized_candidate_matrix.csv",
    )
    write_csv(
        with_annotations(annotations, analysis_before_imputation),
        fraction_dir / "log2_analysis_matrix_before_imputation.csv",
    )
    write_csv(
        with_annotations(annotations, imputed),
        fraction_dir / "log2_analysis_imputed_protein_matrix.csv",
    )
    # Skill-standard aliases. For Nuc, "normalized" means the explicit
    # normalization decision was "none", not that median centering occurred.
    write_csv(
        with_annotations(annotations, analysis_before_imputation),
        fraction_dir / "log2_normalized_protein_matrix.csv",
    )
    write_csv(
        with_annotations(annotations, imputed),
        fraction_dir / "log2_normalized_imputed_protein_matrix.csv",
    )
    write_csv(
        with_annotations(annotations, imputed_mask.astype(bool)),
        fraction_dir / "imputed_value_mask.csv",
    )

    write_csv(
        correlation_before,
        fraction_dir / "sample_correlation_before_normalization.csv",
        index=True,
    )
    write_csv(
        correlation_analysis,
        fraction_dir / "sample_correlation_analysis_used.csv",
        index=True,
    )
    write_csv(
        correlation_imputed,
        fraction_dir / "sample_correlation_imputed_analysis.csv",
        index=True,
    )
    write_csv(pca_scores, fraction_dir / "pca_scores.csv")
    write_csv(pca_explained, fraction_dir / "pca_explained_variance.csv")

    write_csv(
        student_results,
        fraction_dir / "differential_protein_results_student_ttest.csv",
    )
    write_csv(
        student_results,
        fraction_dir / "differential_protein_results.csv",
    )
    write_csv(
        welch_results,
        fraction_dir / "differential_protein_results_welch_sensitivity.csv",
    )
    write_csv(
        student_results.loc[student_results["DEP_exploratory_rawP"]],
        fraction_dir / "significant_proteins_exploratory_rawP.csv",
    )
    write_csv(
        student_results.loc[student_results["DEP_confirmatory_FDR"]],
        fraction_dir / "significant_proteins_confirmatory_FDR.csv",
    )
    # The generic skill filename follows the project-designated main,
    # exploratory/raw-P DEP set; the explicit confirmatory file is always saved.
    write_csv(
        student_results.loc[student_results["DEP_exploratory_rawP"]],
        fraction_dir / "significant_proteins.csv",
    )
    write_csv(target_audit, fraction_dir / "target_proteins_audit.csv")

    input_type_report = "\n".join(
        [
            f"Fraction: {spec.name}",
            f"Input file: {spec.input_filename}",
            f"First worksheet: {sheet_name}",
            "Input type: abundance_matrix (positive linear protein abundance)",
            "Sample mapping: explicit; 4 NS + 4 3dSD; no sample auto-removal",
            f"Normalization used for analysis: {spec.normalization_method}",
            "Recognized low-quality flag columns present: "
            + (", ".join(flag_columns) if flag_columns else "none"),
            "Invalid-value rule: zero, negative, +/-Inf, and non-numeric -> NA",
        ]
    )
    (fraction_dir / "input_type_report.txt").write_text(
        input_type_report + "\n", encoding="utf-8"
    )

    fraction_report = "\n".join(
        [
            f"# {spec.name} fraction QC and analysis report",
            "",
            f"- Input: `{spec.input_filename}` (first sheet `{sheet_name}`).",
            f"- SHA256: `{provenance['sha256']}`.",
            f"- Input rows: {len(data)}; retained proteins: {int(retained.sum())}.",
            "- Samples: all 4 NS and all 4 3dSD samples retained; no automatic "
            "sample exclusion was performed.",
            f"- Missingness filter: NS >= {MIN_VALID_PER_GROUP} AND 3dSD >= "
            f"{MIN_VALID_PER_GROUP} observed values before imputation.",
            f"- Analysis normalization: `{spec.normalization_method}`. "
            + normalization_decision,
            "- Imputation: per-sample left-shifted Gaussian, center mean - 1.8 SD, "
            "width 0.3 SD, seed 1.",
            "- Main test: independent Student two-sample t-test with equal_var=True; "
            "this assumes equal group variances.",
            "- Effect direction: mean(3dSD) - mean(NS).",
            "- Main exploratory DEP: abs(log2FC) >= 0.3 and raw P < 0.05. This "
            "raw-P result is not multiplicity-controlled.",
            "- Confirmatory DEP: abs(log2FC) >= 0.3 and BH-FDR < 0.05.",
            "- Welch's t-test is saved only as a sensitivity analysis.",
            f"- Exploratory DEP count: {int(student_results['DEP_exploratory_rawP'].sum())}.",
            f"- Confirmatory DEP count: {int(student_results['DEP_confirmatory_FDR'].sum())}.",
        ]
    )
    (fraction_dir / "qc_report.md").write_text(
        fraction_report + "\n", encoding="utf-8"
    )

    checks = [
        validation_record(
            spec.name,
            "explicit_sample_columns_present",
            8,
            len(standard_columns),
            len(standard_columns) == 8,
        ),
        validation_record(
            spec.name,
            "NS_samples_retained",
            4,
            len(ns_columns),
            len(ns_columns) == 4,
        ),
        validation_record(
            spec.name,
            "3dSD_samples_retained",
            4,
            len(sd_columns),
            len(sd_columns) == 4,
        ),
        validation_record(
            spec.name,
            "samples_auto_removed",
            0,
            0,
            True,
            "The code has no automatic sample-removal branch.",
        ),
        validation_record(
            spec.name,
            "analysis_matrix_sample_columns",
            8,
            imputed.shape[1],
            imputed.shape[1] == 8,
        ),
        validation_record(
            spec.name,
            "imputed_matrix_missing_values",
            0,
            int(imputed.isna().sum().sum()),
            not imputed.isna().any().any(),
        ),
        validation_record(
            spec.name,
            "PCA_samples",
            8,
            len(pca_scores),
            len(pca_scores) == 8,
        ),
        validation_record(
            spec.name,
            "differential_rows_equal_retained_proteins",
            int(retained.sum()),
            len(student_results),
            len(student_results) == int(retained.sum()),
        ),
        validation_record(
            spec.name,
            "normalization_does_not_change_missingness",
            True,
            bool(
                log2_before.isna().equals(analysis_before_imputation.isna())
            ),
            log2_before.isna().equals(analysis_before_imputation.isna()),
        ),
        validation_record(
            spec.name,
            "target_symbols_audited",
            ";".join(TARGETS.values()),
            ";".join(target_audit["Canonical_gene"].dropna().drop_duplicates()),
            set(target_audit["Canonical_gene"].dropna()) == set(TARGETS.values()),
        ),
    ]
    if spec.name == "Nuc":
        checks.append(
            validation_record(
                spec.name,
                "Nuc_statistics_use_unnormalized_log2_matrix",
                True,
                bool(
                    np.allclose(
                        analysis_before_imputation.to_numpy(),
                        log2_before.to_numpy(),
                        equal_nan=True,
                    )
                ),
                np.allclose(
                    analysis_before_imputation.to_numpy(),
                    log2_before.to_numpy(),
                    equal_nan=True,
                ),
                "Median-normalized candidate is QC-only.",
            )
        )
    else:
        checks.append(
            validation_record(
                spec.name,
                "analysis_uses_fixed_median_centering",
                True,
                bool(
                    np.allclose(
                        analysis_before_imputation.to_numpy(),
                        median_candidate.to_numpy(),
                        equal_nan=True,
                    )
                ),
                np.allclose(
                    analysis_before_imputation.to_numpy(),
                    median_candidate.to_numpy(),
                    equal_nan=True,
                ),
            )
        )

    return FractionResult(
        spec=spec,
        provenance=provenance,
        sheet_name=sheet_name,
        detected_quality_flag_columns=flag_columns,
        sample_metadata=sample_metadata,
        sample_qc=sample_qc,
        column_mapping=column_mapping,
        filtering_summary=filtering_summary,
        missingness_summary=missingness_summary,
        normalization_summary=normalization_summary,
        imputation_summary=imputation_summary,
        student_results=student_results,
        welch_results=welch_results,
        target_audit=target_audit,
        pca_scores=pca_scores,
        validation_checks=checks,
    )


def yaml_quote(value: Any) -> str:
    return json.dumps(str(value), ensure_ascii=False)


def write_analysis_config(
    project_root: Path, output_dir: Path, results: list[FractionResult]
) -> None:
    differences = [
        "Uses all explicitly mapped 4 NS + 4 3dSD samples per fraction; no sample auto-removal.",
        "Uses Nuc normalization=none for statistics and exports a median-centered Nuc candidate for QC only.",
        "Uses fixed ZIP-QC log2 median centering for Cyto and Mem.",
        "Requires at least two observed values in each group before imputation.",
        "Uses left-shifted Gaussian center=mean-1.8SD rather than the ZIP script's minimum-1.8SD implementation.",
        "Uses Student equal-variance t-test as primary and Welch as sensitivity.",
        "Labels raw-P DEP as exploratory and writes BH-FDR DEP separately as confirmatory.",
        "Extracts Gene only from Description GN= and audits TARDBP/U2AF2/EIF4A3 exactly.",
    ]
    lines = [
        "analysis_name: hybrid_3dSD_subcellular_proteomics_reanalysis",
        f"generated_at: {yaml_quote(datetime.now().astimezone().isoformat())}",
        f"project_root: {yaml_quote(project_root)}",
        f"output_dir: {yaml_quote(output_dir)}",
        "software:",
        f"  python: {yaml_quote(platform.python_version())}",
        f"  pandas: {yaml_quote(pd.__version__)}",
        f"  numpy: {yaml_quote(np.__version__)}",
        f"  scipy: {yaml_quote(scipy_version)}",
        "input:",
        "  worksheet: first_sheet_index_0",
        "  intensity_type: abundance_matrix",
        "  invalid_values_to_na: [zero, negative, positive_infinity, negative_infinity, nonnumeric]",
        "  sample_auto_removal: false",
        "filtering:",
        "  mode: abundance_change",
        f"  min_valid_per_group: {MIN_VALID_PER_GROUP}",
        "  rule: NS_observed_n>=2 AND 3dSD_observed_n>=2",
        "normalization:",
        "  formula: x - sample_median + global_median",
        "  Nuc_analysis: none",
        "  Nuc_median_candidate: QC_only",
        "  Cyto_analysis: median_centering",
        "  Mem_analysis: median_centering",
        "imputation:",
        "  method: left_shifted_gaussian_per_sample",
        f"  center: mean-{IMPUTATION_DOWNSHIFT}SD",
        f"  width: {IMPUTATION_WIDTH}SD",
        f"  random_seed: {IMPUTATION_SEED}",
        "statistics:",
        "  comparison_direction: mean_3dSD_minus_mean_NS",
        "  primary_test: independent_student_ttest_equal_var_true",
        "  sensitivity_test: welch_ttest_equal_var_false",
        "  multiple_testing: Benjamini-Hochberg_FDR_within_fraction",
        f"  exploratory_DEP: abs_log2FC>={LOG2FC_CUTOFF}_and_raw_P<{P_CUTOFF}",
        f"  confirmatory_DEP: abs_log2FC>={LOG2FC_CUTOFF}_and_BH_FDR<{FDR_CUTOFF}",
        "targets:",
    ]
    for requested, canonical in TARGETS.items():
        lines.append(f"  {requested}: {canonical}")

    lines.append("fractions:")
    for result in results:
        provenance = result.provenance
        lines.extend(
            [
                f"  {result.spec.name}:",
                f"    input_file: {yaml_quote(provenance['filename'])}",
                f"    first_worksheet: {yaml_quote(result.sheet_name)}",
                f"    size_bytes: {provenance['size_bytes']}",
                f"    mtime: {yaml_quote(provenance['mtime'])}",
                f"    sha256: {provenance['sha256']}",
                f"    normalization_used: {result.spec.normalization_method}",
                "    sample_columns:",
            ]
        )
        for original, standard in result.spec.original_to_standard.items():
            lines.append(f"      {yaml_quote(original)}: {yaml_quote(standard)}")
        if result.detected_quality_flag_columns:
            lines.append("    detected_low_quality_flag_columns:")
            for column in result.detected_quality_flag_columns:
                lines.append(f"      - {yaml_quote(column)}")
        else:
            lines.append("    detected_low_quality_flag_columns: []")

    lines.append("differences_from_legacy_root_and_ZIP_scripts:")
    for difference in differences:
        lines.append(f"  - {yaml_quote(difference)}")

    (output_dir / "analysis_config_used.yaml").write_text(
        "\n".join(lines) + "\n", encoding="utf-8"
    )


def write_combined_outputs(
    output_dir: Path, results: list[FractionResult]
) -> None:
    combined_dir = output_dir / "combined"
    combined_dir.mkdir(parents=True, exist_ok=True)

    combined_student = pd.concat(
        [result.student_results for result in results], ignore_index=True
    )
    combined_welch = pd.concat(
        [result.welch_results for result in results], ignore_index=True
    )
    combined_targets = pd.concat(
        [result.target_audit for result in results], ignore_index=True, sort=False
    )
    combined_sample_qc = pd.concat(
        [result.sample_qc for result in results], ignore_index=True
    )
    combined_filtering = pd.concat(
        [result.filtering_summary for result in results], ignore_index=True
    )
    combined_normalization = pd.concat(
        [result.normalization_summary for result in results], ignore_index=True
    )
    combined_imputation = pd.concat(
        [result.imputation_summary for result in results], ignore_index=True
    )
    combined_mapping = pd.concat(
        [result.column_mapping for result in results], ignore_index=True
    )
    combined_metadata = pd.concat(
        [result.sample_metadata for result in results], ignore_index=True
    )

    write_csv(
        combined_student,
        combined_dir / "differential_protein_results_student_ttest_all_fractions.csv",
    )
    write_csv(
        combined_welch,
        combined_dir / "differential_protein_results_welch_sensitivity_all_fractions.csv",
    )
    write_csv(
        combined_targets,
        combined_dir / "target_proteins_audit_all_fractions.csv",
    )
    write_csv(combined_targets, combined_dir / "target_proteins_audit.csv")
    write_csv(
        combined_sample_qc,
        combined_dir / "sample_qc_summary_all_fractions.csv",
    )
    write_csv(
        combined_filtering,
        combined_dir / "filtering_summary_all_fractions.csv",
    )
    write_csv(
        combined_normalization,
        combined_dir / "normalization_summary_all_fractions.csv",
    )
    write_csv(
        combined_imputation,
        combined_dir / "imputation_summary_all_fractions.csv",
    )
    write_csv(combined_mapping, combined_dir / "column_mapping_report.csv")
    write_csv(combined_metadata, combined_dir / "sample_metadata.csv")

    dep_counts = []
    for result in results:
        student = result.student_results
        target_rows = result.target_audit
        dep_counts.append(
            {
                "Fraction": result.spec.name,
                "Retained_proteins": len(student),
                "Exploratory_rawP_DEP_n": int(
                    student["DEP_exploratory_rawP"].sum()
                ),
                "Confirmatory_FDR_DEP_n": int(student["DEP_confirmatory_FDR"].sum()),
                "Target_input_rows_found_n": int(
                    target_rows["Target_found_in_input"].fillna(False).sum()
                ),
                "Target_canonical_symbols_found_n": int(
                    target_rows.loc[
                        target_rows["Target_found_in_input"].fillna(False),
                        "Canonical_gene",
                    ].nunique()
                ),
            }
        )
    write_csv(pd.DataFrame(dep_counts), combined_dir / "dep_counts_summary.csv")

    # Root-level skill summaries provide quick access without duplicating all
    # large result matrices.
    write_csv(combined_mapping, output_dir / "column_mapping_report.csv")
    write_csv(combined_filtering, output_dir / "filtering_summary.csv")
    write_csv(combined_targets, output_dir / "target_proteins_audit_all_fractions.csv")


def write_root_qc_report(output_dir: Path, results: list[FractionResult]) -> None:
    lines = [
        "# Hybrid 3dSD subcellular proteomics reanalysis QC report",
        "",
        "## Outcome and design",
        "",
        "All three fractions use explicit mappings for four NS and four 3dSD "
        "samples. No sample was automatically removed. Protein filtering was "
        "performed before log2 transformation and imputation, requiring at least "
        "two observed values in each group.",
        "",
        "Nuc statistics use the unnormalized log2 matrix. Its median-centered "
        "candidate is exported only for QC. Cyto and Mem statistics use fixed "
        "log2 median centering: x - sample median + global median.",
        "",
        "The primary test is the independent Student two-sample t-test with "
        "equal_var=True. This explicitly assumes equal variances. Welch results "
        "are saved as a sensitivity analysis. Effect direction is 3dSD minus NS.",
        "",
        "The project-prespecified main DEP rule, abs(log2FC) >= 0.3 and raw P < "
        "0.05, is labeled exploratory/rawP because it is not multiplicity-"
        "controlled. A separate confirmatory table/flag uses abs(log2FC) >= 0.3 "
        "and BH-FDR < 0.05.",
        "",
        "## Input provenance",
        "",
        "| Fraction | File | First sheet | Size (bytes) | mtime | SHA256 |",
        "|---|---|---|---:|---|---|",
    ]
    for result in results:
        provenance = result.provenance
        lines.append(
            f"| {result.spec.name} | {provenance['filename']} | "
            f"{result.sheet_name} | {provenance['size_bytes']} | "
            f"{provenance['mtime']} | `{provenance['sha256']}` |"
        )

    lines.extend(
        [
            "",
            "## Fraction summaries",
            "",
            "| Fraction | Input rows | Retained proteins | Normalization used | "
            "Exploratory raw-P DEP | Confirmatory FDR DEP |",
            "|---|---:|---:|---|---:|---:|",
        ]
    )
    for result in results:
        filtering = result.filtering_summary.iloc[0]
        lines.append(
            f"| {result.spec.name} | {filtering['Input_rows']} | "
            f"{len(result.student_results)} | {result.spec.normalization_method} | "
            f"{int(result.student_results['DEP_exploratory_rawP'].sum())} | "
            f"{int(result.student_results['DEP_confirmatory_FDR'].sum())} |"
        )

    lines.extend(
        [
            "",
            "## Target audit mapping",
            "",
            "Target matching is exact on the upper-case gene symbol extracted "
            "from the Description `GN=` field: TDP43 -> TARDBP, U2AF2 -> U2AF2, "
            "and eIF4A3 -> EIF4A3. Missing targets receive an explicit placeholder "
            "row instead of disappearing silently.",
            "",
            "## Differences from the legacy root/ZIP workflows",
            "",
            "- Uses every explicitly mapped 4+4 sample and contains no automatic "
            "sample-removal path.",
            "- Uses Nuc none, Cyto/Mem fixed median centering, with a QC-only Nuc "
            "candidate.",
            "- Requires NS >= 2 and 3dSD >= 2 observed values before imputation.",
            "- Uses per-sample mean - 1.8 SD as the imputation center, rather than "
            "the ZIP script's minimum - 1.8 SD implementation.",
            "- Uses Student t-test as primary, Welch as sensitivity, and saves both "
            "raw-P exploratory and BH-FDR confirmatory definitions.",
            "- Uses exact target symbols and retains original protein rows rather "
            "than merging by Gene.",
            "",
            "## Interpretation cautions",
            "",
            "Imputation is an analytical assumption and does not recover true "
            "unobserved abundance. Student's t-test assumes equal variances. The "
            "exploratory raw-P DEP set is intentionally not presented as FDR-"
            "controlled evidence. Pearson correlation matrices before imputation "
            "use pairwise observed proteins; PCA uses the analysis-used imputed "
            "matrix, all retained proteins, center-only, with no unit-variance "
            "scaling or variance filter.",
        ]
    )
    (output_dir / "qc_report.md").write_text(
        "\n".join(lines) + "\n", encoding="utf-8"
    )


def write_validation_manifest(
    output_dir: Path, results: list[FractionResult]
) -> pd.DataFrame:
    records: list[dict[str, Any]] = []
    for result in results:
        records.extend(result.validation_checks)
        provenance = result.provenance
        records.append(
            {
                "item_type": "input_file",
                "fraction": result.spec.name,
                "item": provenance["filename"],
                "expected": "exists and SHA256 recorded",
                "observed": provenance["size_bytes"],
                "status": "PASS",
                "relative_path": provenance["path"],
                "size_bytes": provenance["size_bytes"],
                "sha256": provenance["sha256"],
                "notes": f"mtime={provenance['mtime']}",
            }
        )

    manifest_path = output_dir / "validation_manifest.csv"
    for path in sorted(output_dir.rglob("*"), key=lambda value: str(value).lower()):
        if not path.is_file() or path == manifest_path:
            continue
        relative = path.relative_to(output_dir).as_posix()
        size = path.stat().st_size
        records.append(
            {
                "item_type": "output_file",
                "fraction": relative.split("/", maxsplit=1)[0]
                if "/" in relative
                else "root",
                "item": path.name,
                "expected": "exists and non-empty",
                "observed": size,
                "status": "PASS" if size > 0 else "FAIL",
                "relative_path": relative,
                "size_bytes": size,
                "sha256": sha256_file(path),
                "notes": "",
            }
        )

    manifest = pd.DataFrame(records)
    write_csv(manifest, manifest_path)
    return manifest


def main() -> int:
    args = parse_args()
    project_root = args.project_root.expanduser().resolve()
    if not project_root.is_dir():
        raise NotADirectoryError(f"Project root does not exist: {project_root}")

    output_dir = args.output_dir.expanduser()
    if not output_dir.is_absolute():
        output_dir = project_root / output_dir
    output_dir = output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    results: list[FractionResult] = []
    for spec in fraction_specs():
        print(f"[{spec.name}] reading first sheet and running analysis")
        results.append(process_fraction(project_root, output_dir, spec))

    write_combined_outputs(output_dir, results)
    write_analysis_config(project_root, output_dir, results)
    write_root_qc_report(output_dir, results)
    manifest = write_validation_manifest(output_dir, results)

    failures = manifest.loc[manifest["status"].eq("FAIL")]
    if not failures.empty:
        failed_items = failures["item"].astype(str).tolist()
        raise RuntimeError(
            "Validation manifest contains failed checks: " + ", ".join(failed_items)
        )

    print(f"Completed hybrid reanalysis. Results: {output_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
