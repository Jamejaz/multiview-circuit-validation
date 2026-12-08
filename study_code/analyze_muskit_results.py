#!/usr/bin/env python3
"""
Publication-oriented analysis of the Muskit external-comparison experiment.

This script consumes the outputs of muskit_metric_comparison.py and the
original Muskit testResults.txt files. It performs the final statistical and
visual analysis needed for the paper while correcting non-finite p-values.

Key design decisions
1. SIS and CISS are treated as pre-execution similarity measures.
2. Published JSD is treated as continuous behavioral deviation; OIS = 1-JSD.
3. Muskit wrong-output and probability-oracle outcomes are retained as the
   established community comparison. A "FAILED WITH P-Value nan" record is
   classified as indeterminate, not as a probability-oracle failure.
4. The Muskit probability-oracle significance level defaults to alpha=0.05.
5. Spearman correlation is primary because the measures are bounded, skewed,
   contain ties, and are not assumed to be normally distributed.
6. Findings are reported by program and mutation operator, not only pooled.

Default project location
external/muskit

Outputs
muskit_final_analysis/
    tables/      CSV, LaTeX, and Markdown tables
    figures/     PDF, SVG, and 600-dpi PNG figures
    reports/     analysis report, captions, manifest, and settings
    data/        corrected analysis-ready dataset and oracle records

Run
python analyze_muskit_results.py

Optional quick test
python analyze_muskit_results.py --bootstrap 200
"""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
import warnings
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
from scipy.stats import kruskal, mannwhitneyu, spearmanr

warnings.filterwarnings("ignore", category=RuntimeWarning)

# CONFIGURATION

DEFAULT_ROOT = Path(
    r"external/muskit"
)

PROGRAM_ORDER = ["CE", "IQFT", "LittleBV", "QRAM"]
OPERATOR_ORDER = ["Add", "Remove", "Replace"]

SIMILARITY_CUTOFF = 0.95
DEVIATION_CUTOFF = 1.0 - SIMILARITY_CUTOFF
DEFAULT_ALPHA = 0.05
DEFAULT_BOOTSTRAP = 1000
RANDOM_SEED = 42

# IEEE-style final dimensions in inches.
IEEE_SINGLE_COLUMN = 3.50
IEEE_DOUBLE_COLUMN = 7.16

# Accessible and grayscale-distinguishable palette.
COLORS = {
    "SIS": "#0072B2",
    "CISS": "#D55E00",
    "Behavioral": "#009E73",
    "Direct": "#7A5195",
    "Probability": "#EF5675",
    "Valid": "#59A14F",
    "Indeterminate": "#9D9D9D",
    "Random": "#777777",
    "Ideal": "#222222",
}

SUBJECTS = {
    "CE": {
        "folder": "CE",
        "test_results": "testResults.txt",
        "specification": "CE_test_oracle.txt",
    },
    "IQFT": {
        "folder": "IQFT",
        "test_results": "testResults.txt",
        "specification": "IQFT_test_oracle.txt",
    },
    "LittleBV": {
        "folder": "LittleBV",
        "test_results": "testResults.txt",
        "specification": "BV_test_oracle.txt",
    },
    "QRAM": {
        "folder": "QRAM",
        "test_results": "testResults.txt",
        "specification": "QR_test_oracle.txt",
    },
}

TEST_RESULT_PATTERN = re.compile(
    r"^\s*file:\s*(?P<name>.+?)\s+with\s+input\s*\[(?P<input>\d+)\]\s*"
    r"(?P<status>"
    r"FAILED\s+DIRECTLY\s+without\s+checking\s+P-Value"
    r"|FAILED\s+WITH\s+P-Value\s+(?P<failed_p>\S+)"
    r"|VALID\s+WITH\s+P-Value\s+(?P<valid_p>\S+)"
    r")\s*$",
    re.IGNORECASE,
)

SPECIFICATION_PATTERN = re.compile(
    r"^\s*\(\s*(?P<input>\d+)\s*,\s*(?P<output>\d+)\s*\)\s*:\s*"
    r"(?P<probability>[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)\s*$"
)


@dataclass(frozen=True)
class Paths:
    root: Path
    comparison_dir: Path
    experimental_data: Path
    output: Path
    tables: Path
    figures: Path
    reports: Path
    data: Path


def build_paths(root: Path, output: Optional[Path]) -> Paths:
    output_dir = output if output is not None else root / "muskit_final_analysis"
    return Paths(
        root=root,
        comparison_dir=root / "muskit_comparison_outputs",
        experimental_data=root / "Experimental Data",
        output=output_dir,
        tables=output_dir / "tables",
        figures=output_dir / "figures",
        reports=output_dir / "reports",
        data=output_dir / "data",
    )


# GENERAL UTILITIES

def canonical_mutant_name(value: str) -> str:
    name = Path(str(value).strip()).name
    if name.lower().endswith(".py"):
        name = name[:-3]
    return re.sub(r"\s+", "", name).lower()


def safe_float(value: Any) -> Optional[float]:
    try:
        result = float(value)
    except (TypeError, ValueError):
        return None
    return result


def is_finite_number(value: Any) -> bool:
    try:
        return math.isfinite(float(value))
    except (TypeError, ValueError):
        return False


def ensure_directories(paths: Paths) -> None:
    for directory in [paths.output, paths.tables, paths.figures, paths.reports, paths.data]:
        directory.mkdir(parents=True, exist_ok=True)


def choose_serif_font() -> str:
    available = {font.name for font in font_manager.fontManager.ttflist}
    for candidate in ["Times New Roman", "Nimbus Roman", "Liberation Serif", "DejaVu Serif"]:
        if candidate in available:
            return candidate
    return "DejaVu Serif"


def configure_matplotlib() -> str:
    font_name = choose_serif_font()
    plt.rcParams.update(
        {
            "font.family": font_name,
            "font.size": 8.0,
            "axes.titlesize": 9.0,
            "axes.labelsize": 8.5,
            "xtick.labelsize": 7.5,
            "ytick.labelsize": 7.5,
            "legend.fontsize": 7.5,
            "figure.titlesize": 10.0,
            "axes.linewidth": 0.8,
            "lines.linewidth": 1.2,
            "lines.markersize": 4.0,
            "xtick.major.width": 0.8,
            "ytick.major.width": 0.8,
            "xtick.major.size": 3.0,
            "ytick.major.size": 3.0,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "savefig.bbox": "tight",
            "savefig.pad_inches": 0.03,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    return font_name


def save_figure(fig: plt.Figure, paths: Paths, stem: str) -> None:
    fig.tight_layout()
    for suffix, kwargs in [
        ("pdf", {}),
        ("svg", {}),
        ("png", {"dpi": 600}),
    ]:
        fig.savefig(paths.figures / f"{stem}.{suffix}", **kwargs)
    plt.close(fig)


def dataframe_to_markdown(df: pd.DataFrame) -> str:
    try:
        return df.to_markdown(index=False)
    except ImportError:
        return df.to_string(index=False)


def save_table(df: pd.DataFrame, paths: Paths, stem: str, latex_float: str = "%.3f") -> None:
    df.to_csv(paths.tables / f"{stem}.csv", index=False)
    (paths.tables / f"{stem}.md").write_text(dataframe_to_markdown(df), encoding="utf-8")
    try:
        latex = df.to_latex(
            index=False,
            escape=True,
            float_format=lambda value: latex_float % value if isinstance(value, (float, np.floating)) else str(value),
        )
        (paths.tables / f"{stem}.tex").write_text(latex, encoding="utf-8")
    except Exception as exc:
        (paths.tables / f"{stem}_latex_error.txt").write_text(str(exc), encoding="utf-8")


def require_columns(df: pd.DataFrame, columns: Iterable[str], source: str) -> None:
    missing = [column for column in columns if column not in df.columns]
    if missing:
        raise ValueError(f"{source} is missing required columns: {missing}")


def q1(values: pd.Series) -> float:
    return float(values.quantile(0.25))


def q3(values: pd.Series) -> float:
    return float(values.quantile(0.75))


def iqr(values: pd.Series) -> float:
    return q3(values) - q1(values)


def format_median_iqr(values: pd.Series, decimals: int = 3) -> str:
    finite = pd.to_numeric(values, errors="coerce").dropna()
    if finite.empty:
        return "NA"
    return (
        f"{finite.median():.{decimals}f} "
        f"[{finite.quantile(0.25):.{decimals}f}, {finite.quantile(0.75):.{decimals}f}]"
    )


def percent(numerator: float, denominator: float) -> float:
    return 100.0 * numerator / denominator if denominator else np.nan


def holm_adjust(p_values: Sequence[float]) -> List[float]:
    p = np.asarray(p_values, dtype=float)
    order = np.argsort(p)
    adjusted = np.empty_like(p)
    running = 0.0
    m = len(p)
    for rank, idx in enumerate(order):
        candidate = (m - rank) * p[idx]
        running = max(running, candidate)
        adjusted[idx] = min(1.0, running)
    return adjusted.tolist()


# LOAD AND CORRECT ORACLE RECORDS

def parse_specification_inputs(path: Path) -> set[int]:
    inputs: set[int] = set()
    with path.open("r", encoding="utf-8-sig", errors="replace") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line:
                continue
            match = SPECIFICATION_PATTERN.match(line)
            if not match:
                raise ValueError(f"Unrecognized specification line {path}:{line_number}: {line[:160]!r}")
            inputs.add(int(match.group("input")))
    return inputs


def parse_corrected_test_results(
    program: str,
    path: Path,
    specification_inputs: set[int],
    alpha: float,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    records: List[Dict[str, Any]] = []
    issues: List[Dict[str, Any]] = []

    with path.open("r", encoding="utf-8-sig", errors="replace") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line:
                continue
            match = TEST_RESULT_PATTERN.match(line)
            if not match:
                issues.append(
                    {
                        "program": program,
                        "line": line_number,
                        "issue": "unparsed_test_result_line",
                        "text": line[:300],
                    }
                )
                continue

            status_text = match.group("status").lower()
            p_value: Optional[float] = None
            consistency = "not_applicable"

            if status_text.startswith("failed directly"):
                corrected_status = "direct_failure"
                published_status = "direct_failure"
            elif status_text.startswith("failed with"):
                published_status = "probability_failure"
                p_value = safe_float(match.group("failed_p"))
                if p_value is None or not math.isfinite(p_value):
                    corrected_status = "indeterminate"
                    consistency = "non_finite_p_value"
                elif p_value < alpha:
                    corrected_status = "probability_failure"
                    consistency = "consistent"
                else:
                    # Preserve the numeric decision rule rather than a contradictory label.
                    corrected_status = "valid"
                    consistency = "published_failure_but_p_not_below_alpha"
            else:
                published_status = "valid"
                p_value = safe_float(match.group("valid_p"))
                if p_value is None or not math.isfinite(p_value):
                    corrected_status = "indeterminate"
                    consistency = "non_finite_p_value"
                elif p_value >= alpha:
                    corrected_status = "valid"
                    consistency = "consistent"
                else:
                    corrected_status = "probability_failure"
                    consistency = "published_valid_but_p_below_alpha"

            input_value = int(match.group("input"))
            records.append(
                {
                    "program": program,
                    "mutant_key": canonical_mutant_name(match.group("name")),
                    "input": input_value,
                    "is_specification_input": input_value in specification_inputs,
                    "published_status": published_status,
                    "corrected_status": corrected_status,
                    "p_value": p_value,
                    "p_value_finite": p_value is not None and math.isfinite(p_value),
                    "threshold_consistency": consistency,
                    "source_line": line_number,
                }
            )

    return pd.DataFrame(records), pd.DataFrame(issues)


def aggregate_corrected_oracle(records: pd.DataFrame) -> pd.DataFrame:
    if records.empty:
        return pd.DataFrame()

    selected = records[records["is_specification_input"]].copy()
    rows: List[Dict[str, Any]] = []

    for (program, mutant_key), group in selected.groupby(["program", "mutant_key"], observed=True):
        status_counts = group["corrected_status"].value_counts()
        total = len(group)
        direct = int(status_counts.get("direct_failure", 0))
        probability = int(status_counts.get("probability_failure", 0))
        valid = int(status_counts.get("valid", 0))
        indeterminate = int(status_counts.get("indeterminate", 0))
        determinate = direct + probability + valid
        finite_p = pd.to_numeric(group.loc[group["p_value_finite"], "p_value"], errors="coerce").dropna()

        rows.append(
            {
                "program": program,
                "mutant_key": mutant_key,
                "corrected_oracle_test_count_spec": total,
                "corrected_determinate_count_spec": determinate,
                "corrected_wrong_output_count_spec": direct,
                "corrected_probability_failure_count_spec": probability,
                "corrected_valid_count_spec": valid,
                "corrected_indeterminate_count_spec": indeterminate,
                "corrected_wrong_output_rate_spec_all": direct / total if total else np.nan,
                "corrected_probability_failure_rate_spec_all": probability / total if total else np.nan,
                "corrected_oracle_impact_rate_spec_all": (direct + probability) / total if total else np.nan,
                "corrected_indeterminate_rate_spec": indeterminate / total if total else np.nan,
                "corrected_wrong_output_rate_spec_determinate": direct / determinate if determinate else np.nan,
                "corrected_probability_failure_rate_spec_determinate": probability / determinate if determinate else np.nan,
                "corrected_oracle_impact_rate_spec_determinate": (direct + probability) / determinate if determinate else np.nan,
                "corrected_valid_rate_spec_determinate": valid / determinate if determinate else np.nan,
                "corrected_p_value_median_spec": float(finite_p.median()) if not finite_p.empty else np.nan,
                "corrected_killed_at_least_once_spec": bool(direct + probability > 0) if determinate else np.nan,
            }
        )

    return pd.DataFrame(rows)


def load_data(paths: Paths, alpha: float) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    main_path = paths.comparison_dir / "muskit_metric_comparison.csv"
    input_path = paths.comparison_dir / "muskit_input_level_ois.csv"
    audit_path = paths.comparison_dir / "muskit_dataset_audit.csv"
    exclusion_path = paths.comparison_dir / "muskit_exclusions.csv"

    for path in [main_path, input_path, audit_path, exclusion_path]:
        if not path.exists():
            raise FileNotFoundError(f"Required input not found: {path}")

    main = pd.read_csv(main_path)
    input_level = pd.read_csv(input_path)
    audit = pd.read_csv(audit_path)
    exclusions = pd.read_csv(exclusion_path)

    require_columns(
        main,
        [
            "program", "mutant_key", "mutation_operator", "SIS", "CISS",
            "JSD_published_mean", "SIS_time_sec", "CISS_time_sec",
            "CISS_edge_diff", "CISS_node_diff", "CISS_order_diff",
            "CISS_interaction_diff", "CISS_usage_diff",
            "SIS_gate_diff", "SIS_depth_diff", "SIS_cx_diff", "SIS_dag_diff",
        ],
        str(main_path),
    )

    all_records: List[pd.DataFrame] = []
    all_issues: List[pd.DataFrame] = []
    for program, config in SUBJECTS.items():
        subject_dir = paths.experimental_data / config["folder"]
        spec_path = subject_dir / config["specification"]
        result_path = subject_dir / config["test_results"]
        if not spec_path.exists() or not result_path.exists():
            raise FileNotFoundError(f"Missing Muskit subject files for {program}: {spec_path}, {result_path}")
        specification_inputs = parse_specification_inputs(spec_path)
        records, issues = parse_corrected_test_results(program, result_path, specification_inputs, alpha)
        all_records.append(records)
        if not issues.empty:
            all_issues.append(issues)

    oracle_records = pd.concat(all_records, ignore_index=True)
    oracle_issues = pd.concat(all_issues, ignore_index=True) if all_issues else pd.DataFrame(
        columns=["program", "line", "issue", "text"]
    )
    corrected_oracle = aggregate_corrected_oracle(oracle_records)

    analysis = main.merge(
        corrected_oracle,
        on=["program", "mutant_key"],
        how="left",
        validate="one_to_one",
    )

    # Numeric and categorical preparation.
    analysis["program"] = pd.Categorical(analysis["program"], PROGRAM_ORDER, ordered=True)
    analysis["mutation_operator"] = pd.Categorical(
        analysis["mutation_operator"], OPERATOR_ORDER, ordered=True
    )
    analysis["SIS_deviation"] = 1.0 - pd.to_numeric(analysis["SIS"], errors="coerce")
    analysis["CISS_deviation"] = 1.0 - pd.to_numeric(analysis["CISS"], errors="coerce")
    analysis["OIS_published_mean"] = 1.0 - pd.to_numeric(analysis["JSD_published_mean"], errors="coerce")
    analysis["behavioral_deviation"] = pd.to_numeric(analysis["JSD_published_mean"], errors="coerce")

    analysis["SIS_flag_095"] = analysis["SIS"] < SIMILARITY_CUTOFF
    analysis["CISS_flag_095"] = analysis["CISS"] < SIMILARITY_CUTOFF
    analysis["behavioral_flag_095"] = analysis["OIS_published_mean"] < SIMILARITY_CUTOFF
    analysis["preexecution_union_flag_095"] = analysis["SIS_flag_095"] | analysis["CISS_flag_095"]

    analysis["visibility_class_detailed"] = analysis.apply(classify_visibility_detailed, axis=1)
    analysis["visibility_class_primary"] = analysis.apply(classify_visibility_primary, axis=1)

    analysis.to_csv(paths.data / "muskit_analysis_ready_corrected.csv", index=False)
    oracle_records.to_csv(paths.data / "muskit_oracle_records_corrected.csv", index=False)
    oracle_issues.to_csv(paths.data / "muskit_oracle_parse_issues.csv", index=False)

    return analysis, input_level, audit, exclusions, oracle_records


# CLASSIFICATION AND STATISTICS

def classify_visibility_detailed(row: pd.Series) -> str:
    sis = bool(row["SIS_flag_095"])
    ciss = bool(row["CISS_flag_095"])
    behavior = bool(row["behavioral_flag_095"])

    if behavior and sis and ciss:
        return "Multi-view visible"
    if behavior and (not sis) and ciss:
        return "Structurally hidden"
    if behavior and sis and (not ciss):
        return "CISS-hidden / SIS-only"
    if behavior and (not sis) and (not ciss):
        return "Pre-execution hidden"
    if (not behavior) and sis and ciss:
        return "Joint representation-only"
    if (not behavior) and sis and (not ciss):
        return "SIS-only representation response"
    if (not behavior) and (not sis) and ciss:
        return "CISS-only representation response"
    return "Low-response"


def classify_visibility_primary(row: pd.Series) -> str:
    behavior = bool(row["behavioral_flag_095"])
    sis = bool(row["SIS_flag_095"])
    ciss = bool(row["CISS_flag_095"])
    if behavior and sis and ciss:
        return "Behavioral + both pre-execution"
    if behavior and (not sis) and ciss:
        return "Behavioral + CISS only"
    if behavior and sis and (not ciss):
        return "Behavioral + SIS only"
    if behavior and (not sis) and (not ciss):
        return "Behavioral hidden from both"
    if (not behavior) and (sis or ciss):
        return "Representation-only response"
    return "Low-response"


def spearman_with_status(x: pd.Series, y: pd.Series) -> Tuple[int, float, str]:
    pair = pd.DataFrame({"x": pd.to_numeric(x, errors="coerce"), "y": pd.to_numeric(y, errors="coerce")}).dropna()
    n = len(pair)
    if n < 8:
        return n, np.nan, "insufficient_n"
    if pair["x"].nunique() < 2:
        return n, np.nan, "constant_predictor"
    if pair["y"].nunique() < 2:
        return n, np.nan, "constant_outcome"
    rho = float(spearmanr(pair["x"], pair["y"]).statistic)
    return n, rho, "ok"


def bootstrap_spearman_ci(
    df: pd.DataFrame,
    x_col: str,
    y_col: str,
    strata: Sequence[str],
    repetitions: int,
    seed: int,
) -> Tuple[float, float]:
    work = df[list(strata) + [x_col, y_col]].copy()
    work[x_col] = pd.to_numeric(work[x_col], errors="coerce")
    work[y_col] = pd.to_numeric(work[y_col], errors="coerce")
    work = work.dropna(subset=[x_col, y_col])
    if len(work) < 8 or work[x_col].nunique() < 2 or work[y_col].nunique() < 2:
        return np.nan, np.nan

    rng = np.random.default_rng(seed)
    grouped = [group for _, group in work.groupby(list(strata), observed=True, dropna=False)] if strata else [work]
    estimates: List[float] = []
    for _ in range(repetitions):
        samples = []
        for group in grouped:
            indices = rng.integers(0, len(group), len(group))
            samples.append(group.iloc[indices])
        sample = pd.concat(samples, ignore_index=True)
        if sample[x_col].nunique() < 2 or sample[y_col].nunique() < 2:
            continue
        value = spearmanr(sample[x_col], sample[y_col]).statistic
        if np.isfinite(value):
            estimates.append(float(value))
    if len(estimates) < max(50, repetitions // 10):
        return np.nan, np.nan
    return float(np.quantile(estimates, 0.025)), float(np.quantile(estimates, 0.975))


def cliffs_delta(x: pd.Series, y: pd.Series) -> float:
    a = pd.to_numeric(x, errors="coerce").dropna().to_numpy()
    b = pd.to_numeric(y, errors="coerce").dropna().to_numpy()
    if len(a) == 0 or len(b) == 0:
        return np.nan
    u = mannwhitneyu(a, b, alternative="two-sided").statistic
    return float(2.0 * u / (len(a) * len(b)) - 1.0)


def bootstrap_cliffs_ci(
    x: pd.Series,
    y: pd.Series,
    repetitions: int,
    seed: int,
) -> Tuple[float, float]:
    a = pd.to_numeric(x, errors="coerce").dropna().to_numpy()
    b = pd.to_numeric(y, errors="coerce").dropna().to_numpy()
    if len(a) < 3 or len(b) < 3:
        return np.nan, np.nan
    rng = np.random.default_rng(seed)
    values = []
    for _ in range(repetitions):
        aa = a[rng.integers(0, len(a), len(a))]
        bb = b[rng.integers(0, len(b), len(b))]
        u = mannwhitneyu(aa, bb, alternative="two-sided").statistic
        values.append(2.0 * u / (len(aa) * len(bb)) - 1.0)
    return float(np.quantile(values, 0.025)), float(np.quantile(values, 0.975))


def epsilon_squared_kruskal(h_stat: float, n: int, groups: int) -> float:
    if n <= groups:
        return np.nan
    return float(max(0.0, (h_stat - groups + 1.0) / (n - groups)))


# TABLE GENERATION

def table_dataset_coverage(
    analysis: pd.DataFrame, input_level: pd.DataFrame, audit: pd.DataFrame, exclusions: pd.DataFrame
) -> pd.DataFrame:
    successful = analysis.groupby("program", observed=True).size().rename("Successfully evaluated")
    excluded = exclusions.groupby("program").size().rename("Excluded")
    oracle_matched = analysis.groupby("program", observed=True)["corrected_oracle_test_count_spec"].apply(
        lambda s: int(s.notna().sum())
    ).rename("Oracle-matched mutants")
    indeterminate = analysis.groupby("program", observed=True)["corrected_indeterminate_count_spec"].sum(min_count=1).rename(
        "Indeterminate oracle tests"
    )
    ois_rows = input_level.groupby("program").size().rename("Input-level JSD comparisons")

    generated = audit.set_index("program")["mutant_file_count_processed"].rename("Downloaded mutants")
    spec_inputs = audit.set_index("program")["specification_input_count"].rename("Specification inputs")

    table = pd.concat(
        [generated, successful, excluded, oracle_matched, spec_inputs, ois_rows, indeterminate], axis=1
    ).fillna(0).reset_index().rename(columns={"index": "Program", "program": "Program"})

    numeric_columns = [column for column in table.columns if column != "Program"]
    table[numeric_columns] = table[numeric_columns].astype(int)
    total = {"Program": "Total"}
    for column in numeric_columns:
        total[column] = int(table[column].sum())
    return pd.concat([table, pd.DataFrame([total])], ignore_index=True)


def table_exclusions(exclusions: pd.DataFrame) -> pd.DataFrame:
    def classify(text: str) -> str:
        lower = str(text).lower()
        if "ccx() missing" in lower:
            return "Malformed CCX insertion"
        if "cswap() missing" in lower:
            return "Malformed CSWAP insertion"
        if "index out of range" in lower or "list index" in lower:
            return "Invalid qubit index"
        return "Other construction failure"

    work = exclusions.copy()
    work["Exclusion category"] = work["text"].map(classify)
    table = (
        work.groupby(["program", "Exclusion category"], observed=True)
        .size()
        .rename("Count")
        .reset_index()
        .rename(columns={"program": "Program"})
    )
    totals = table.groupby("Exclusion category", as_index=False)["Count"].sum()
    totals.insert(0, "Program", "Total")
    return pd.concat([table, totals], ignore_index=True)


def table_distribution_diagnostics(analysis: pd.DataFrame) -> pd.DataFrame:
    variables = {
        "SIS deviation": "SIS_deviation",
        "CISS deviation": "CISS_deviation",
        "Behavioral deviation (JSD)": "behavioral_deviation",
        "Corrected oracle-impact rate": "corrected_oracle_impact_rate_spec_determinate",
    }
    rows = []
    for label, column in variables.items():
        values = pd.to_numeric(analysis[column], errors="coerce").dropna()
        rows.append(
            {
                "Variable": label,
                "n": len(values),
                "Mean": values.mean(),
                "Std": values.std(),
                "Median": values.median(),
                "Q1": values.quantile(0.25),
                "Q3": values.quantile(0.75),
                "IQR": values.quantile(0.75) - values.quantile(0.25),
                "Skewness": values.skew(),
                "Minimum": values.min(),
                "Maximum": values.max(),
                "Zero mass (%)": percent((values == 0).sum(), len(values)),
                "One mass (%)": percent((values == 1).sum(), len(values)),
            }
        )
    return pd.DataFrame(rows)


def table_metric_response_by_operator(analysis: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for operator in OPERATOR_ORDER:
        group = analysis[analysis["mutation_operator"] == operator]
        if group.empty:
            continue
        rows.append(
            {
                "Operator": operator,
                "n": len(group),
                "SIS deviation, median [Q1, Q3]": format_median_iqr(group["SIS_deviation"]),
                "CISS deviation, median [Q1, Q3]": format_median_iqr(group["CISS_deviation"]),
                "Behavioral JSD, median [Q1, Q3]": format_median_iqr(group["behavioral_deviation"]),
                "SIS flagged (%)": percent(group["SIS_flag_095"].sum(), len(group)),
                "CISS flagged (%)": percent(group["CISS_flag_095"].sum(), len(group)),
                "Behavioral deviation flagged (%)": percent(group["behavioral_flag_095"].sum(), len(group)),
            }
        )
    return pd.DataFrame(rows)


def table_component_response(analysis: pd.DataFrame) -> pd.DataFrame:
    component_map = {
        "SIS gate-count": "SIS_gate_diff",
        "SIS depth": "SIS_depth_diff",
        "SIS CX-count": "SIS_cx_diff",
        "SIS DAG-summary": "SIS_dag_diff",
        "CISS edge": "CISS_edge_diff",
        "CISS node semantics": "CISS_node_diff",
        "CISS order": "CISS_order_diff",
        "CISS interaction": "CISS_interaction_diff",
        "CISS qubit usage": "CISS_usage_diff",
    }
    rows = []
    for operator in OPERATOR_ORDER:
        group = analysis[analysis["mutation_operator"] == operator]
        row: Dict[str, Any] = {"Operator": operator, "n": len(group)}
        for label, column in component_map.items():
            row[f"Median {label}"] = pd.to_numeric(group[column], errors="coerce").median()
        rows.append(row)
    return pd.DataFrame(rows)


def table_corrected_oracle_outcomes(analysis: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for program in PROGRAM_ORDER:
        for operator in OPERATOR_ORDER:
            group = analysis[
                (analysis["program"] == program) & (analysis["mutation_operator"] == operator)
            ]
            group = group[group["corrected_oracle_test_count_spec"].notna()]
            if group.empty:
                continue
            total = group["corrected_oracle_test_count_spec"].sum()
            determinate = group["corrected_determinate_count_spec"].sum()
            direct = group["corrected_wrong_output_count_spec"].sum()
            probability = group["corrected_probability_failure_count_spec"].sum()
            valid = group["corrected_valid_count_spec"].sum()
            indeterminate = group["corrected_indeterminate_count_spec"].sum()
            rows.append(
                {
                    "Program": program,
                    "Operator": operator,
                    "Mutants": len(group),
                    "Specification tests": int(total),
                    "Determinate tests": int(determinate),
                    "Wrong-output (%)": percent(direct, determinate),
                    "Probability-oracle failure (%)": percent(probability, determinate),
                    "Valid (%)": percent(valid, determinate),
                    "Indeterminate (%) of all tests": percent(indeterminate, total),
                    "Median mutant oracle-impact rate": group[
                        "corrected_oracle_impact_rate_spec_determinate"
                    ].median(),
                }
            )
    return pd.DataFrame(rows)


def table_associations(analysis: pd.DataFrame, bootstrap: int) -> pd.DataFrame:
    comparisons = [
        ("SIS deviation", "SIS_deviation", "Behavioral JSD", "behavioral_deviation"),
        ("CISS deviation", "CISS_deviation", "Behavioral JSD", "behavioral_deviation"),
        ("SIS deviation", "SIS_deviation", "Wrong-output rate", "corrected_wrong_output_rate_spec_determinate"),
        ("CISS deviation", "CISS_deviation", "Wrong-output rate", "corrected_wrong_output_rate_spec_determinate"),
        ("Behavioral JSD", "behavioral_deviation", "Wrong-output rate", "corrected_wrong_output_rate_spec_determinate"),
        ("SIS deviation", "SIS_deviation", "Probability-failure rate", "corrected_probability_failure_rate_spec_determinate"),
        ("CISS deviation", "CISS_deviation", "Probability-failure rate", "corrected_probability_failure_rate_spec_determinate"),
        ("Behavioral JSD", "behavioral_deviation", "Probability-failure rate", "corrected_probability_failure_rate_spec_determinate"),
        ("SIS deviation", "SIS_deviation", "Corrected oracle-impact rate", "corrected_oracle_impact_rate_spec_determinate"),
        ("CISS deviation", "CISS_deviation", "Corrected oracle-impact rate", "corrected_oracle_impact_rate_spec_determinate"),
        ("Behavioral JSD", "behavioral_deviation", "Corrected oracle-impact rate", "corrected_oracle_impact_rate_spec_determinate"),
    ]

    scopes: List[Tuple[str, pd.DataFrame, Sequence[str]]] = [
        ("Pooled (program/operator-stratified CI)", analysis, ["program", "mutation_operator"])
    ]
    scopes += [(program, analysis[analysis["program"] == program], ["mutation_operator"]) for program in PROGRAM_ORDER]

    rows = []
    seed_counter = 0
    for scope_name, scope_df, strata in scopes:
        for predictor_label, predictor, outcome_label, outcome in comparisons:
            n, rho, status = spearman_with_status(scope_df[predictor], scope_df[outcome])
            if status == "ok":
                low, high = bootstrap_spearman_ci(
                    scope_df, predictor, outcome, strata, bootstrap, RANDOM_SEED + seed_counter
                )
            else:
                low, high = np.nan, np.nan
            rows.append(
                {
                    "Scope": scope_name,
                    "Predictor": predictor_label,
                    "Outcome": outcome_label,
                    "n": n,
                    "Spearman rho": rho,
                    "Bootstrap 95% CI lower": low,
                    "Bootstrap 95% CI upper": high,
                    "Status": status,
                }
            )
            seed_counter += 1
    return pd.DataFrame(rows)


def table_incremental_coverage(analysis: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for operator in OPERATOR_ORDER + ["All"]:
        group = analysis if operator == "All" else analysis[analysis["mutation_operator"] == operator]
        behavior = group[group["behavioral_flag_095"]]
        no_behavior = group[~group["behavioral_flag_095"]]
        sis_misses = behavior[~behavior["SIS_flag_095"]]
        rows.append(
            {
                "Operator": operator,
                "Mutants": len(group),
                "Behaviorally visible mutants": len(behavior),
                "SIS behavioral coverage (%)": percent(behavior["SIS_flag_095"].sum(), len(behavior)),
                "CISS behavioral coverage (%)": percent(behavior["CISS_flag_095"].sum(), len(behavior)),
                "SIS-or-CISS behavioral coverage (%)": percent(
                    behavior["preexecution_union_flag_095"].sum(), len(behavior)
                ),
                "CISS recovery among SIS misses (%)": percent(
                    sis_misses["CISS_flag_095"].sum(), len(sis_misses)
                ),
                "Behavior hidden from both (n)": int(
                    ((behavior["SIS_flag_095"] == False) & (behavior["CISS_flag_095"] == False)).sum()
                ),
                "SIS representation-only rate (%)": percent(no_behavior["SIS_flag_095"].sum(), len(no_behavior)),
                "CISS representation-only rate (%)": percent(no_behavior["CISS_flag_095"].sum(), len(no_behavior)),
            }
        )
    return pd.DataFrame(rows)


def table_visibility_classes(analysis: pd.DataFrame) -> pd.DataFrame:
    table = (
        analysis.groupby(["mutation_operator", "visibility_class_detailed"], observed=True)
        .size()
        .rename("Count")
        .reset_index()
        .rename(columns={"mutation_operator": "Operator", "visibility_class_detailed": "Visibility class"})
    )
    operator_totals = table.groupby("Operator", observed=True)["Count"].transform("sum")
    table["Within-operator (%)"] = 100.0 * table["Count"] / operator_totals
    return table


def table_runtime(analysis: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for scope_name, group in [("Overall", analysis)] + [
        (program, analysis[analysis["program"] == program]) for program in PROGRAM_ORDER
    ]:
        sis = pd.to_numeric(group["SIS_time_sec"], errors="coerce").dropna()
        ciss = pd.to_numeric(group["CISS_time_sec"], errors="coerce").dropna()
        rows.append(
            {
                "Scope": scope_name,
                "n": len(group),
                "SIS runtime median (ms)": 1000.0 * sis.median(),
                "SIS runtime IQR (ms)": 1000.0 * iqr(sis),
                "CISS runtime median (ms)": 1000.0 * ciss.median(),
                "CISS runtime IQR (ms)": 1000.0 * iqr(ciss),
                "Median CISS/SIS runtime ratio": ciss.median() / sis.median() if sis.median() > 0 else np.nan,
            }
        )
    return pd.DataFrame(rows)


def table_operator_tests(analysis: pd.DataFrame, bootstrap: int) -> Tuple[pd.DataFrame, pd.DataFrame]:
    metrics = {
        "SIS deviation": "SIS_deviation",
        "CISS deviation": "CISS_deviation",
        "Behavioral JSD": "behavioral_deviation",
    }
    omnibus_rows = []
    pairwise_rows = []
    pairs = [("Add", "Remove"), ("Add", "Replace"), ("Remove", "Replace")]
    seed_counter = 0

    for metric_label, column in metrics.items():
        arrays = [
            pd.to_numeric(analysis.loc[analysis["mutation_operator"] == operator, column], errors="coerce").dropna()
            for operator in OPERATOR_ORDER
        ]
        h, p_value = kruskal(*arrays)
        omnibus_rows.append(
            {
                "Metric": metric_label,
                "Kruskal-Wallis H": h,
                "df": len(arrays) - 1,
                "p-value": p_value,
                "Epsilon-squared": epsilon_squared_kruskal(h, sum(len(a) for a in arrays), len(arrays)),
                "Interpretation": "Exploratory; mutant observations share four reference programs",
            }
        )

        metric_p_values = []
        metric_records = []
        for first, second in pairs:
            x = analysis.loc[analysis["mutation_operator"] == first, column]
            y = analysis.loc[analysis["mutation_operator"] == second, column]
            x_clean = pd.to_numeric(x, errors="coerce").dropna()
            y_clean = pd.to_numeric(y, errors="coerce").dropna()
            test = mannwhitneyu(x_clean, y_clean, alternative="two-sided")
            delta = cliffs_delta(x_clean, y_clean)
            low, high = bootstrap_cliffs_ci(x_clean, y_clean, min(bootstrap, 1000), RANDOM_SEED + seed_counter)
            record = {
                "Metric": metric_label,
                "Group A": first,
                "Group B": second,
                "n A": len(x_clean),
                "n B": len(y_clean),
                "Mann-Whitney U": test.statistic,
                "Raw p-value": test.pvalue,
                "Cliff's delta (A-B)": delta,
                "Bootstrap 95% CI lower": low,
                "Bootstrap 95% CI upper": high,
            }
            metric_records.append(record)
            metric_p_values.append(test.pvalue)
            seed_counter += 1
        adjusted = holm_adjust(metric_p_values)
        for record, adjusted_p in zip(metric_records, adjusted):
            record["Holm-adjusted p-value"] = adjusted_p
            pairwise_rows.append(record)

    return pd.DataFrame(omnibus_rows), pd.DataFrame(pairwise_rows)


def build_cost_coverage(analysis: pd.DataFrame) -> pd.DataFrame:
    work = analysis.dropna(subset=["SIS_deviation", "CISS_deviation", "behavioral_deviation"]).copy()
    work["behaviorally_visible"] = work["behavioral_deviation"] > DEVIATION_CUTOFF
    work["SIS_rank"] = work.groupby("program", observed=True)["SIS_deviation"].rank(
        method="average", pct=True
    )
    work["CISS_rank"] = work.groupby("program", observed=True)["CISS_deviation"].rank(
        method="average", pct=True
    )
    work["Ideal_rank"] = work.groupby("program", observed=True)["behavioral_deviation"].rank(
        method="average", pct=True
    )

    total_visible = int(work["behaviorally_visible"].sum())
    total_behavior_mass = float(work["behavioral_deviation"].sum())
    rows = []
    budgets = np.arange(0.05, 1.0001, 0.05)

    strategies = {
        "SIS": "SIS_rank",
        "CISS": "CISS_rank",
        "Behavioral ideal upper bound": "Ideal_rank",
    }

    for budget in budgets:
        for strategy, rank_column in strategies.items():
            selected_parts = []
            for _, group in work.groupby("program", observed=True):
                n_select = max(1, int(math.ceil(budget * len(group))))
                selected_parts.append(group.nlargest(n_select, rank_column))
            selected = pd.concat(selected_parts, ignore_index=False).drop_duplicates()
            rows.append(
                {
                    "OIS evaluation budget (%)": 100.0 * budget,
                    "Strategy": strategy,
                    "Selected mutants": len(selected),
                    "Behavioral-visible coverage (%)": percent(
                        selected["behaviorally_visible"].sum(), total_visible
                    ),
                    "Behavioral-deviation mass captured (%)": percent(
                        selected["behavioral_deviation"].sum(), total_behavior_mass
                    ),
                }
            )
        rows.append(
            {
                "OIS evaluation budget (%)": 100.0 * budget,
                "Strategy": "Random expected baseline",
                "Selected mutants": int(round(budget * len(work))),
                "Behavioral-visible coverage (%)": 100.0 * budget,
                "Behavioral-deviation mass captured (%)": 100.0 * budget,
            }
        )

    table = pd.DataFrame(rows)
    return table


def table_cost_coverage_summary(cost_curve: pd.DataFrame) -> pd.DataFrame:
    budgets = [25.0, 50.0, 75.0]
    mask = np.zeros(len(cost_curve), dtype=bool)
    values = cost_curve["OIS evaluation budget (%)"].to_numpy(dtype=float)
    for budget in budgets:
        mask |= np.isclose(values, budget, atol=1e-8)
    summary = cost_curve.loc[mask].copy()
    summary["OIS evaluation budget (%)"] = summary["OIS evaluation budget (%)"].round(6)
    return summary[
        [
            "OIS evaluation budget (%)", "Strategy", "Selected mutants",
            "Behavioral-visible coverage (%)", "Behavioral-deviation mass captured (%)",
        ]
    ]


# FIGURES

def add_panel_label(ax: plt.Axes, label: str) -> None:
    ax.text(-0.13, 1.04, label, transform=ax.transAxes, fontsize=10, fontweight="bold", va="top")


def figure_cross_metric_response(analysis: pd.DataFrame, paths: Paths) -> None:
    metrics = [
        ("SIS_deviation", "SIS deviation", COLORS["SIS"]),
        ("CISS_deviation", "CISS deviation", COLORS["CISS"]),
        ("behavioral_deviation", "Behavioral deviation (JSD)", COLORS["Behavioral"]),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(IEEE_DOUBLE_COLUMN, 2.55), sharey=True)
    for panel, (ax, (column, title, color)) in enumerate(zip(axes, metrics)):
        data = [
            pd.to_numeric(
                analysis.loc[analysis["mutation_operator"] == operator, column], errors="coerce"
            ).dropna().to_numpy()
            for operator in OPERATOR_ORDER
        ]
        box = ax.boxplot(
            data,
            tick_labels=OPERATOR_ORDER,
            patch_artist=True,
            widths=0.58,
            whis=1.5,
            showfliers=True,
            flierprops={"marker": ".", "markersize": 1.8, "alpha": 0.25, "markeredgecolor": color},
            medianprops={"color": "black", "linewidth": 1.2},
            whiskerprops={"linewidth": 0.8},
            capprops={"linewidth": 0.8},
        )
        for patch in box["boxes"]:
            patch.set_facecolor(color)
            patch.set_alpha(0.45)
            patch.set_edgecolor("black")
            patch.set_linewidth(0.8)
        ax.axhline(DEVIATION_CUTOFF, color="#444444", linestyle="--", linewidth=0.8)
        ax.set_title(title)
        ax.set_xlabel("Mutation operator")
        ax.set_ylim(-0.02, 1.02)
        ax.grid(axis="y", linewidth=0.35, alpha=0.35)
        add_panel_label(ax, f"({chr(97 + panel)})")
    axes[0].set_ylabel("Deviation from reference")
    save_figure(fig, paths, "Fig_01_cross_metric_response_by_operator")


def draw_heatmap(ax: plt.Axes, matrix: np.ndarray, row_labels: List[str], col_labels: List[str], title: str) -> None:
    image = ax.imshow(matrix, aspect="auto", cmap="cividis", vmin=0.0, vmax=max(0.05, np.nanmax(matrix)))
    ax.set_xticks(np.arange(len(col_labels)))
    ax.set_xticklabels(col_labels, rotation=35, ha="right")
    ax.set_yticks(np.arange(len(row_labels)))
    ax.set_yticklabels(row_labels)
    ax.set_title(title)
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            value = matrix[i, j]
            if np.isfinite(value):
                normalized = value / max(np.nanmax(matrix), 1e-12)
                text_color = "white" if normalized > 0.55 else "black"
                ax.text(j, i, f"{value:.2f}", ha="center", va="center", fontsize=6.7, color=text_color)
    return image


def figure_component_heatmaps(analysis: pd.DataFrame, paths: Paths) -> None:
    sis_components = [
        ("Gate count", "SIS_gate_diff"),
        ("Depth", "SIS_depth_diff"),
        ("CX count", "SIS_cx_diff"),
        ("DAG summary", "SIS_dag_diff"),
    ]
    ciss_components = [
        ("Edge", "CISS_edge_diff"),
        ("Node semantics", "CISS_node_diff"),
        ("Order", "CISS_order_diff"),
        ("Interaction", "CISS_interaction_diff"),
        ("Qubit usage", "CISS_usage_diff"),
    ]
    sis_matrix = np.array(
        [
            [analysis.loc[analysis["mutation_operator"] == operator, col].median() for _, col in sis_components]
            for operator in OPERATOR_ORDER
        ]
    )
    ciss_matrix = np.array(
        [
            [analysis.loc[analysis["mutation_operator"] == operator, col].median() for _, col in ciss_components]
            for operator in OPERATOR_ORDER
        ]
    )
    fig, axes = plt.subplots(1, 2, figsize=(IEEE_DOUBLE_COLUMN, 2.65))
    im1 = draw_heatmap(
        axes[0], sis_matrix, OPERATOR_ORDER, [name for name, _ in sis_components], "SIS component response"
    )
    im2 = draw_heatmap(
        axes[1], ciss_matrix, OPERATOR_ORDER, [name for name, _ in ciss_components], "CISS component response"
    )
    add_panel_label(axes[0], "(a)")
    add_panel_label(axes[1], "(b)")
    fig.colorbar(im1, ax=axes[0], fraction=0.045, pad=0.03, label="Median discrepancy")
    fig.colorbar(im2, ax=axes[1], fraction=0.045, pad=0.03, label="Median discrepancy")
    save_figure(fig, paths, "Fig_02_metric_component_response_heatmaps")


def figure_oracle_composition(analysis: pd.DataFrame, paths: Paths) -> None:
    table = table_corrected_oracle_outcomes(analysis)
    labels = [f"{row.Program}\n{row.Operator}" for row in table.itertuples(index=False)]
    components = [
        ("Wrong-output (%)", "Wrong-output", COLORS["Direct"]),
        ("Probability-oracle failure (%)", "Probability failure", COLORS["Probability"]),
        ("Valid (%)", "Valid", COLORS["Valid"]),
        ("Indeterminate (%) of all tests", "Indeterminate", COLORS["Indeterminate"]),
    ]
    # Determinate percentages and indeterminate percentages have different denominators.
    # Convert all to the full test denominator from raw counts for a proper 100% stack.
    grouped = []
    for program in PROGRAM_ORDER:
        for operator in OPERATOR_ORDER:
            group = analysis[(analysis["program"] == program) & (analysis["mutation_operator"] == operator)]
            group = group[group["corrected_oracle_test_count_spec"].notna()]
            if group.empty:
                continue
            total = group["corrected_oracle_test_count_spec"].sum()
            grouped.append(
                {
                    "label": f"{program}\n{operator}",
                    "Wrong-output": percent(group["corrected_wrong_output_count_spec"].sum(), total),
                    "Probability failure": percent(group["corrected_probability_failure_count_spec"].sum(), total),
                    "Valid": percent(group["corrected_valid_count_spec"].sum(), total),
                    "Indeterminate": percent(group["corrected_indeterminate_count_spec"].sum(), total),
                }
            )
    plot_df = pd.DataFrame(grouped)
    x = np.arange(len(plot_df))
    fig, ax = plt.subplots(figsize=(IEEE_DOUBLE_COLUMN, 3.05))
    bottom = np.zeros(len(plot_df))
    for label, color in [
        ("Wrong-output", COLORS["Direct"]),
        ("Probability failure", COLORS["Probability"]),
        ("Valid", COLORS["Valid"]),
        ("Indeterminate", COLORS["Indeterminate"]),
    ]:
        values = plot_df[label].to_numpy()
        ax.bar(x, values, bottom=bottom, label=label, color=color, edgecolor="black", linewidth=0.35)
        bottom += values
    ax.set_xticks(x)
    ax.set_xticklabels(plot_df["label"], rotation=0)
    ax.set_ylabel("Share of specification tests (%)")
    ax.set_ylim(0, 100)
    ax.legend(ncol=4, loc="upper center", bbox_to_anchor=(0.5, 1.17), frameon=False)
    ax.grid(axis="y", linewidth=0.35, alpha=0.35)
    save_figure(fig, paths, "Fig_03_corrected_muskit_oracle_outcomes")


def figure_visibility_classes(analysis: pd.DataFrame, paths: Paths) -> None:
    order = [
        "Behavioral + both pre-execution",
        "Behavioral + CISS only",
        "Behavioral + SIS only",
        "Behavioral hidden from both",
        "Representation-only response",
        "Low-response",
    ]
    palette = ["#4E79A7", "#F28E2B", "#E15759", "#B07AA1", "#76B7B2", "#BAB0AC"]
    pivot = (
        analysis.groupby(["mutation_operator", "visibility_class_primary"], observed=True)
        .size()
        .unstack(fill_value=0)
        .reindex(index=OPERATOR_ORDER, columns=order, fill_value=0)
    )
    percentages = pivot.div(pivot.sum(axis=1), axis=0) * 100.0
    fig, ax = plt.subplots(figsize=(IEEE_DOUBLE_COLUMN, 2.65))
    left = np.zeros(len(percentages))
    y = np.arange(len(percentages))
    for category, color in zip(order, palette):
        values = percentages[category].to_numpy()
        ax.barh(y, values, left=left, color=color, edgecolor="black", linewidth=0.35, label=category)
        left += values
    ax.set_yticks(y)
    ax.set_yticklabels(OPERATOR_ORDER)
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xlabel("Mutants within operator (%)")
    ax.legend(ncol=2, loc="upper center", bbox_to_anchor=(0.5, 1.30), frameon=False)
    ax.grid(axis="x", linewidth=0.35, alpha=0.35)
    save_figure(fig, paths, "Fig_04_mutation_visibility_classes")


def figure_preexecution_vs_behavior(analysis: pd.DataFrame, paths: Paths) -> None:
    program_colors = {
        "CE": "#0072B2",
        "IQFT": "#D55E00",
        "LittleBV": "#009E73",
        "QRAM": "#CC79A7",
    }
    fig, axes = plt.subplots(1, 2, figsize=(IEEE_DOUBLE_COLUMN, 2.80), sharex=False, sharey=True)
    for panel, (ax, x_col, label) in enumerate(
        [
            (axes[0], "SIS_deviation", "SIS deviation"),
            (axes[1], "CISS_deviation", "CISS deviation"),
        ]
    ):
        for program in PROGRAM_ORDER:
            group = analysis[analysis["program"] == program]
            ax.scatter(
                group[x_col], group["behavioral_deviation"],
                s=8, alpha=0.30, color=program_colors[program], label=program,
                linewidths=0,
            )
        n, rho, status = spearman_with_status(analysis[x_col], analysis["behavioral_deviation"])
        rho_text = f"Spearman $\\rho$={rho:.2f}" if status == "ok" else f"Spearman: {status}"
        ax.text(0.04, 0.94, rho_text, transform=ax.transAxes, va="top", fontsize=7.5,
                bbox={"facecolor": "white", "alpha": 0.85, "edgecolor": "none", "pad": 2})
        ax.axvline(DEVIATION_CUTOFF, color="#555555", linestyle="--", linewidth=0.7)
        ax.axhline(DEVIATION_CUTOFF, color="#555555", linestyle="--", linewidth=0.7)
        ax.set_xlabel(label)
        ax.set_xlim(-0.02, 1.02)
        ax.set_ylim(-0.02, 1.02)
        ax.grid(linewidth=0.3, alpha=0.25)
        add_panel_label(ax, f"({chr(97 + panel)})")
    axes[0].set_ylabel("Behavioral deviation (JSD)")
    handles = [Line2D([0], [0], marker="o", linestyle="", color=program_colors[p], label=p, markersize=4) for p in PROGRAM_ORDER]
    fig.legend(handles=handles, ncol=4, loc="upper center", bbox_to_anchor=(0.5, 1.06), frameon=False)
    save_figure(fig, paths, "Fig_05_preexecution_vs_behavioral_deviation")


def figure_cost_coverage(cost_curve: pd.DataFrame, paths: Paths) -> None:
    styles = {
        "SIS": (COLORS["SIS"], "-", "o"),
        "CISS": (COLORS["CISS"], "-", "s"),
        "Random expected baseline": (COLORS["Random"], "--", None),
        "Behavioral ideal upper bound": (COLORS["Ideal"], ":", None),
    }
    fig, ax = plt.subplots(figsize=(IEEE_SINGLE_COLUMN, 2.65))
    for strategy, group in cost_curve.groupby("Strategy", observed=True):
        color, linestyle, marker = styles[strategy]
        ax.plot(
            group["OIS evaluation budget (%)"],
            group["Behavioral-visible coverage (%)"],
            label=strategy,
            color=color,
            linestyle=linestyle,
            marker=marker,
            markevery=2,
            markersize=3.0,
        )
    ax.set_xlabel("Mutants selected for behavioral evaluation (%)")
    ax.set_ylabel("Behaviorally visible mutants retained (%)")
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 102)
    ax.grid(linewidth=0.35, alpha=0.35)
    ax.legend(loc="lower right", frameon=False)
    save_figure(fig, paths, "Fig_06_preexecution_cost_coverage")


def figure_runtime(analysis: pd.DataFrame, paths: Paths) -> None:
    sis = 1000.0 * pd.to_numeric(analysis["SIS_time_sec"], errors="coerce").dropna()
    ciss = 1000.0 * pd.to_numeric(analysis["CISS_time_sec"], errors="coerce").dropna()
    fig, ax = plt.subplots(figsize=(IEEE_SINGLE_COLUMN, 2.50))
    box = ax.boxplot(
        [sis, ciss], tick_labels=["SIS", "CISS"], patch_artist=True, whis=1.5,
        showfliers=True,
        flierprops={"marker": ".", "markersize": 1.6, "alpha": 0.20},
        medianprops={"color": "black", "linewidth": 1.2},
    )
    for patch, color in zip(box["boxes"], [COLORS["SIS"], COLORS["CISS"]]):
        patch.set_facecolor(color)
        patch.set_alpha(0.50)
        patch.set_edgecolor("black")
    ax.set_yscale("log")
    ax.set_ylabel("Runtime per circuit pair (ms, log scale)")
    ax.grid(axis="y", linewidth=0.35, alpha=0.35)
    save_figure(fig, paths, "Fig_07_preexecution_runtime")


def figure_program_operator_reliability(analysis: pd.DataFrame, paths: Paths) -> None:
    columns = []
    values = []
    for metric_label, metric_col in [("SIS", "SIS_deviation"), ("CISS", "CISS_deviation")]:
        for operator in OPERATOR_ORDER:
            columns.append(f"{metric_label}\n{operator}")
    for program in PROGRAM_ORDER:
        row = []
        for metric_label, metric_col in [("SIS", "SIS_deviation"), ("CISS", "CISS_deviation")]:
            for operator in OPERATOR_ORDER:
                group = analysis[
                    (analysis["program"] == program) & (analysis["mutation_operator"] == operator)
                ]
                _, rho, status = spearman_with_status(group[metric_col], group["behavioral_deviation"])
                row.append(rho if status == "ok" else np.nan)
        values.append(row)
    matrix = np.asarray(values, dtype=float)
    fig, ax = plt.subplots(figsize=(IEEE_DOUBLE_COLUMN, 2.55))
    image = ax.imshow(matrix, aspect="auto", cmap="coolwarm", vmin=-1, vmax=1)
    ax.set_xticks(np.arange(len(columns)))
    ax.set_xticklabels(columns)
    ax.set_yticks(np.arange(len(PROGRAM_ORDER)))
    ax.set_yticklabels(PROGRAM_ORDER)
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            value = matrix[i, j]
            text = "NA" if not np.isfinite(value) else f"{value:.2f}"
            ax.text(j, i, text, ha="center", va="center", fontsize=7,
                    color="white" if np.isfinite(value) and abs(value) > 0.55 else "black")
    ax.set_title("Spearman association with behavioral JSD by subject and operator")
    fig.colorbar(image, ax=ax, fraction=0.025, pad=0.02, label="Spearman $\\rho$")
    save_figure(fig, paths, "Fig_08_cross_subject_association_reliability")


# REPORTS AND MANIFEST

def build_figure_manifest(paths: Paths) -> pd.DataFrame:
    rows = [
        {
            "Figure": "Fig. 1",
            "File stem": "Fig_01_cross_metric_response_by_operator",
            "Recommended placement": "Main paper",
            "Purpose": "Compares the full SIS, CISS, and behavioral-deviation distributions across Add, Remove, and Replace mutants.",
            "Caption note": "The center line is the median; boxes span Q1-Q3; whiskers extend to the most extreme values within 1.5×IQR; dots are observations beyond the whiskers. The dashed line is the 0.05 deviation cutoff corresponding to a 0.95 similarity score.",
        },
        {
            "Figure": "Fig. 2",
            "File stem": "Fig_02_metric_component_response_heatmaps",
            "Recommended placement": "Main paper",
            "Purpose": "Explains which SIS and CISS components drive each operator-level response.",
            "Caption note": "Cells report median component discrepancy; darker values denote larger representation-level change.",
        },
        {
            "Figure": "Fig. 3",
            "File stem": "Fig_03_corrected_muskit_oracle_outcomes",
            "Recommended placement": "Main paper or appendix",
            "Purpose": "Shows wrong-output, finite-p probability failure, valid, and indeterminate Muskit oracle outcomes.",
            "Caption note": "Non-finite p-values are indeterminate and are not counted as probability-oracle failures.",
        },
        {
            "Figure": "Fig. 4",
            "File stem": "Fig_04_mutation_visibility_classes",
            "Recommended placement": "Main paper",
            "Purpose": "Classifies mutants according to agreement and disagreement among pre-execution and behavioral views.",
            "Caption note": "Each horizontal bar sums to 100% within one mutation operator.",
        },
        {
            "Figure": "Fig. 5",
            "File stem": "Fig_05_preexecution_vs_behavioral_deviation",
            "Recommended placement": "Main paper",
            "Purpose": "Shows continuous alignment and divergence between SIS/CISS deviation and behavioral JSD.",
            "Caption note": "Dashed lines mark the 0.05 deviation threshold. Spearman correlation is used because scores are bounded and non-normal.",
        },
        {
            "Figure": "Fig. 6",
            "File stem": "Fig_06_preexecution_cost_coverage",
            "Recommended placement": "Main paper",
            "Purpose": "Quantifies how SIS- or CISS-based prioritization changes the number of behavioral checks and retained behavioral coverage.",
            "Caption note": "Selection is ranked within each program before pooling, preventing one subject program from dominating the budget.",
        },
        {
            "Figure": "Fig. 7",
            "File stem": "Fig_07_preexecution_runtime",
            "Recommended placement": "Appendix or discussion",
            "Purpose": "Compares SIS and CISS pre-execution computation time.",
            "Caption note": "The y-axis is logarithmic; the boxplot follows the same median/IQR/1.5×IQR convention as Fig. 1.",
        },
        {
            "Figure": "Fig. 8",
            "File stem": "Fig_08_cross_subject_association_reliability",
            "Recommended placement": "Appendix or robustness section",
            "Purpose": "Shows whether metric-behavior associations persist across programs and operators.",
            "Caption note": "NA indicates insufficient variation for a meaningful Spearman coefficient.",
        },
    ]
    manifest = pd.DataFrame(rows)
    manifest.to_csv(paths.reports / "figure_manifest.csv", index=False)
    (paths.reports / "figure_captions.md").write_text(dataframe_to_markdown(manifest), encoding="utf-8")
    return manifest


def build_table_manifest(paths: Paths) -> pd.DataFrame:
    rows = [
        ("Table 1", "table_01_dataset_coverage", "Main paper", "External dataset coverage, oracle matching, invalid mutants, and input-level comparisons."),
        ("Table 2", "table_02_metric_response_by_operator", "Main paper", "Median/IQR metric response and 0.95-cutoff flagging by mutation operator."),
        ("Table 3", "table_03_metric_component_response", "Appendix", "SIS and CISS component-level response by operator."),
        ("Table 4", "table_04_corrected_oracle_outcomes", "Main paper or appendix", "Corrected Muskit wrong-output, probability, valid, and indeterminate outcomes."),
        ("Table 5", "table_05_spearman_associations", "Main paper", "Spearman associations with stratified bootstrap confidence intervals."),
        ("Table 6", "table_06_incremental_coverage", "Main paper", "SIS/CISS behavioral coverage, incremental recovery, hidden mutants, and representation-only response."),
        ("Table 7", "table_07_visibility_classes", "Appendix", "Detailed mutation visibility classification."),
        ("Table 8", "table_08_runtime", "Main paper or appendix", "SIS and CISS runtime distribution and ratio."),
        ("Table 9", "table_09_cost_coverage_summary", "Main paper", "Behavioral coverage retained at 25%, 50%, and 75% evaluation budgets."),
        ("Table S1", "table_S01_distribution_diagnostics", "Supplement", "Distribution diagnostics supporting use of non-parametric statistics."),
        ("Table S2", "table_S02_operator_omnibus_tests", "Supplement", "Exploratory Kruskal-Wallis tests and epsilon-squared effect sizes."),
        ("Table S3", "table_S03_pairwise_cliffs_delta", "Supplement", "Pairwise operator comparisons with Cliff's delta and Holm correction."),
        ("Table S4", "table_S04_exclusions", "Supplement", "Classification of the 48 invalid externally supplied mutants."),
    ]
    manifest = pd.DataFrame(rows, columns=["Table", "File stem", "Recommended placement", "Purpose"])
    manifest.to_csv(paths.reports / "table_manifest.csv", index=False)
    (paths.reports / "table_manifest.md").write_text(dataframe_to_markdown(manifest), encoding="utf-8")
    return manifest


def build_analysis_report(
    analysis: pd.DataFrame,
    exclusions: pd.DataFrame,
    oracle_records: pd.DataFrame,
    incremental: pd.DataFrame,
    runtime: pd.DataFrame,
    cost_summary: pd.DataFrame,
    paths: Paths,
    alpha: float,
    font_name: str,
) -> None:
    total = len(analysis)
    behavior = analysis[analysis["behavioral_flag_095"]]
    no_behavior = analysis[~analysis["behavioral_flag_095"]]
    sis_misses = behavior[~behavior["SIS_flag_095"]]
    all_row = incremental[incremental["Operator"] == "All"].iloc[0]
    overall_runtime = runtime[runtime["Scope"] == "Overall"].iloc[0]
    nan_records = int((oracle_records["corrected_status"] == "indeterminate").sum())
    mismatch_records = int(
        oracle_records["threshold_consistency"].isin(
            ["published_failure_but_p_not_below_alpha", "published_valid_but_p_below_alpha"]
        ).sum()
    )

    lines = [
        "# Muskit external-comparison analysis report",
        "",
        "## Analysis status",
        "",
        f"- Successfully evaluated mutants: **{total:,}**.",
        f"- Excluded malformed external mutants: **{len(exclusions):,}**.",
        f"- Input-level published-distribution comparisons: **{int(analysis['ois_input_count'].sum()):,}**.",
        f"- Non-finite Muskit p-value records reclassified as indeterminate: **{nan_records:,}**.",
        f"- Finite status/p-value inconsistencies at alpha={alpha:.2f}: **{mismatch_records:,}**.",
        "",
        "## Primary threshold-based findings",
        "",
        f"The operating point is similarity < {SIMILARITY_CUTOFF:.2f}, equivalent to deviation > {DEVIATION_CUTOFF:.2f}.",
        "",
        f"- Behaviorally visible mutants: **{len(behavior):,}/{total:,} ({percent(len(behavior), total):.2f}%)**.",
        f"- SIS flags **{int(analysis['SIS_flag_095'].sum()):,}/{total:,} ({percent(analysis['SIS_flag_095'].sum(), total):.2f}%)**.",
        f"- CISS flags **{int(analysis['CISS_flag_095'].sum()):,}/{total:,} ({percent(analysis['CISS_flag_095'].sum(), total):.2f}%)**.",
        f"- SIS behavioral coverage: **{all_row['SIS behavioral coverage (%)']:.2f}%**.",
        f"- CISS behavioral coverage: **{all_row['CISS behavioral coverage (%)']:.2f}%**.",
        f"- SIS-or-CISS behavioral coverage: **{all_row['SIS-or-CISS behavioral coverage (%)']:.2f}%**.",
        f"- CISS recovery among behaviorally visible SIS misses: **{all_row['CISS recovery among SIS misses (%)']:.2f}%**.",
        f"- Behaviorally visible mutants hidden from both pre-execution metrics: **{int(all_row['Behavior hidden from both (n)']):,}**.",
        f"- CISS representation-only response among low-JSD mutants: **{all_row['CISS representation-only rate (%)']:.2f}%**.",
        "",
        "## Runtime",
        "",
        f"- SIS median runtime: **{overall_runtime['SIS runtime median (ms)']:.4f} ms** per circuit pair.",
        f"- CISS median runtime: **{overall_runtime['CISS runtime median (ms)']:.4f} ms** per circuit pair.",
        f"- Median CISS/SIS runtime ratio: **{overall_runtime['Median CISS/SIS runtime ratio']:.2f}×**.",
        "",
        "## Cost-coverage operating points",
        "",
        dataframe_to_markdown(cost_summary.round(2)),
        "",
        "## Interpretation guardrails",
        "",
        "- CISS is not a behavioral-equivalence test. A CISS response can occur without a large published JSD.",
        "- Published JSD is based on Muskit's supplied output distributions. Its computation time does not include the original circuit-execution cost, so this external experiment must not claim a measured SIS/CISS-versus-OIS runtime saving.",
        "- The external benchmark contains four reference programs. Pooled mutant-level p-values can look overly precise; the paper should emphasize distributions, effect sizes, within-program results, and bootstrap intervals.",
        "- Add, Remove, and Replace are externally supplied mutation families. The result does not directly validate the Trojan, reorder, or qubit-swap operators from the internal QASMBench corpus.",
        "",
        "## Figure production settings",
        "",
        f"- Serif font selected by the script: **{font_name}**.",
        "- Final figure width: 3.50 in for single-column figures and 7.16 in for double-column figures.",
        "- Vector outputs: PDF and SVG. Raster output: 600-dpi PNG.",
        "- Final-size labels are approximately 8-9 pt; ticks and legends are approximately 7.5 pt.",
    ]
    (paths.reports / "analysis_report.md").write_text("\n".join(lines), encoding="utf-8")


# MAIN PIPELINE

def run_analysis(paths: Paths, alpha: float, bootstrap: int) -> None:
    ensure_directories(paths)
    font_name = configure_matplotlib()

    print("=" * 78)
    print("MUSKIT FINAL ANALYSIS")
    print("=" * 78)
    print(f"Root:       {paths.root}")
    print(f"Output:     {paths.output}")
    print(f"Alpha:      {alpha}")
    print(f"Bootstrap:  {bootstrap}")
    print(f"Figure font:{font_name}")

    analysis, input_level, audit, exclusions, oracle_records = load_data(paths, alpha)

    # Tables.
    coverage = table_dataset_coverage(analysis, input_level, audit, exclusions)
    exclusions_table = table_exclusions(exclusions)
    diagnostics = table_distribution_diagnostics(analysis)
    metric_response = table_metric_response_by_operator(analysis)
    components = table_component_response(analysis)
    oracle_table = table_corrected_oracle_outcomes(analysis)
    associations = table_associations(analysis, bootstrap)
    incremental = table_incremental_coverage(analysis)
    visibility = table_visibility_classes(analysis)
    runtime = table_runtime(analysis)
    omnibus, pairwise = table_operator_tests(analysis, bootstrap)
    cost_curve = build_cost_coverage(analysis)
    cost_summary = table_cost_coverage_summary(cost_curve)

    save_table(coverage, paths, "table_01_dataset_coverage")
    save_table(metric_response, paths, "table_02_metric_response_by_operator")
    save_table(components, paths, "table_03_metric_component_response")
    save_table(oracle_table, paths, "table_04_corrected_oracle_outcomes")
    save_table(associations, paths, "table_05_spearman_associations")
    save_table(incremental, paths, "table_06_incremental_coverage")
    save_table(visibility, paths, "table_07_visibility_classes")
    save_table(runtime, paths, "table_08_runtime")
    save_table(cost_summary, paths, "table_09_cost_coverage_summary")
    save_table(diagnostics, paths, "table_S01_distribution_diagnostics")
    save_table(omnibus, paths, "table_S02_operator_omnibus_tests")
    save_table(pairwise, paths, "table_S03_pairwise_cliffs_delta")
    save_table(exclusions_table, paths, "table_S04_exclusions")
    save_table(cost_curve, paths, "table_S05_full_cost_coverage_curve")

    # Figures.
    figure_cross_metric_response(analysis, paths)
    figure_component_heatmaps(analysis, paths)
    figure_oracle_composition(analysis, paths)
    figure_visibility_classes(analysis, paths)
    figure_preexecution_vs_behavior(analysis, paths)
    figure_cost_coverage(cost_curve, paths)
    figure_runtime(analysis, paths)
    figure_program_operator_reliability(analysis, paths)

    build_figure_manifest(paths)
    build_table_manifest(paths)
    build_analysis_report(
        analysis, exclusions, oracle_records, incremental, runtime, cost_summary,
        paths, alpha, font_name,
    )

    settings = {
        "root": str(paths.root),
        "input_comparison_directory": str(paths.comparison_dir),
        "experimental_data_directory": str(paths.experimental_data),
        "output_directory": str(paths.output),
        "similarity_cutoff": SIMILARITY_CUTOFF,
        "deviation_cutoff": DEVIATION_CUTOFF,
        "muskit_probability_alpha": alpha,
        "bootstrap_repetitions": bootstrap,
        "random_seed": RANDOM_SEED,
        "font": font_name,
        "single_column_width_inches": IEEE_SINGLE_COLUMN,
        "double_column_width_inches": IEEE_DOUBLE_COLUMN,
        "raster_dpi": 600,
        "primary_association": "Spearman rank correlation",
        "nonfinite_p_value_handling": "indeterminate",
    }
    (paths.reports / "analysis_settings.json").write_text(
        json.dumps(settings, indent=2), encoding="utf-8"
    )

    print("\nAnalysis complete.")
    print(f"Corrected dataset: {paths.data / 'muskit_analysis_ready_corrected.csv'}")
    print(f"Main report:       {paths.reports / 'analysis_report.md'}")
    print(f"Tables:            {paths.tables}")
    print(f"Figures:           {paths.figures}")
    print("=" * 78)


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Final publication analysis for the Muskit comparison.")
    parser.add_argument("--root", type=Path, default=DEFAULT_ROOT, help="Muskit project root directory.")
    parser.add_argument("--output", type=Path, default=None, help="Optional output directory.")
    parser.add_argument(
        "--alpha", type=float, default=DEFAULT_ALPHA,
        help="Probability-oracle significance level. Default: 0.05.",
    )
    parser.add_argument(
        "--bootstrap", type=int, default=DEFAULT_BOOTSTRAP,
        help="Bootstrap repetitions for confidence intervals. Default: 1000.",
    )
    args = parser.parse_args(argv)
    if not (0.0 < args.alpha < 1.0):
        parser.error("--alpha must be between 0 and 1.")
    if args.bootstrap < 100:
        parser.error("--bootstrap must be at least 100.")
    return args


def main(argv: Optional[Sequence[str]] = None) -> int:
    try:
        args = parse_args(argv)
        paths = build_paths(args.root.resolve(), args.output.resolve() if args.output else None)
        run_analysis(paths, args.alpha, args.bootstrap)
        return 0
    except Exception as exc:
        print(f"\n[ERROR] {type(exc).__name__}: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
