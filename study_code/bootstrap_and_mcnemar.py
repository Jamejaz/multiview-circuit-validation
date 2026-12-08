"""Bootstrap intervals and McNemar test on full_metric_corpus.csv.

(1) 95% percentile bootstrap intervals (5,000 resamples, unit = reference-mutant
    pair) for flag rate, behavioral coverage and blind-spot recovery.
(2) McNemar test of SIS against CISS (IGS_main) flags on mutants with OIS below
    the threshold.

Outputs: table_bootstrap_ci_5000.csv, table_mcnemar_sis_vs_ciss.csv
"""
import sys
import numpy as np
import pandas as pd
from scipy.stats import chi2, binomtest

CORPUS_PATH = sys.argv[1]
OUT_DIR = sys.argv[2]
THRESHOLD = 0.95
N_BOOT = 5000
SEED = 2026

df = pd.read_csv(CORPUS_PATH)
ois = df.dropna(subset=["SIS", "IGS_main", "OIS"]).copy()
print(f"OIS-compatible rows: {len(ois)}")

rng = np.random.default_rng(SEED)


def boot_ci(mask_num, mask_den, reps=N_BOOT):
    """Percentile bootstrap CI for proportion mask_num.sum()/mask_den.sum(),
    resampling the underlying rows (reference-mutant pairs) with replacement."""
    idx_den = np.where(mask_den)[0]
    if len(idx_den) == 0:
        return np.nan, np.nan, np.nan
    point = mask_num[idx_den].mean() * 100
    vals = []
    n = len(idx_den)
    for _ in range(reps):
        samp = idx_den[rng.integers(0, n, n)]
        vals.append(mask_num[samp].mean() * 100)
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return point, lo, hi


sis_flag = (ois["SIS"] < THRESHOLD).to_numpy()
ciss_flag = (ois["IGS_main"] < THRESHOLD).to_numpy()
ois_visible = (ois["OIS"] < THRESHOLD).to_numpy()
structural_blind = ~sis_flag  # SIS >= threshold

rows = []
# Flag rate
for name, flag in [("SIS_flag_rate_pct", sis_flag), ("CISS_flag_rate_pct", ciss_flag)]:
    pt, lo, hi = boot_ci(flag, np.ones(len(ois), dtype=bool))
    rows.append({"quantity": name, "point_pct": pt, "ci95_low": lo, "ci95_high": hi, "n_reps": N_BOOT})

# Behavioral coverage: among OIS-visible mutants, proportion also flagged
for name, flag in [("SIS_behavioral_coverage_pct", sis_flag), ("CISS_behavioral_coverage_pct", ciss_flag)]:
    pt, lo, hi = boot_ci(flag & ois_visible, ois_visible)
    rows.append({"quantity": name, "point_pct": pt, "ci95_low": lo, "ci95_high": hi, "n_reps": N_BOOT})

# Blind-spot recovery: among SIS structural blind spots (SIS>=t), proportion CISS catches
pt, lo, hi = boot_ci(ciss_flag & structural_blind, structural_blind)
rows.append({"quantity": "CISS_blindspot_recovery_pct", "point_pct": pt, "ci95_low": lo, "ci95_high": hi, "n_reps": N_BOOT})

boot_df = pd.DataFrame(rows)
boot_df.to_csv(f"{OUT_DIR}/table_bootstrap_ci_5000.csv", index=False)
print("\n=== Bootstrap CIs (5,000 resamples, percentile method) ===")
print(boot_df.to_string(index=False))

# McNemar's test: SIS vs CISS flagging, restricted to OIS-visible mutants
sub_sis = sis_flag[ois_visible]
sub_ciss = ciss_flag[ois_visible]
n11 = int(np.sum(sub_sis & sub_ciss))
n10 = int(np.sum(sub_sis & ~sub_ciss))
n01 = int(np.sum(~sub_sis & sub_ciss))
n00 = int(np.sum(~sub_sis & ~sub_ciss))
b, c = n10, n01

if b + c > 0:
    stat_cc = (abs(b - c) - 1) ** 2 / (b + c)  # continuity-corrected chi2
    p_chi2 = float(1 - chi2.cdf(stat_cc, df=1))
    p_exact = float(binomtest(min(b, c), b + c, 0.5).pvalue)
else:
    stat_cc, p_chi2, p_exact = np.nan, np.nan, np.nan

mcnemar_df = pd.DataFrame([{
    "n_OIS_visible": int(ois_visible.sum()),
    "both_flag": n11, "SIS_only": n10, "CISS_only": n01, "neither_flag": n00,
    "chi2_continuity_corrected": stat_cc, "p_value_chi2": p_chi2,
    "p_value_exact_binomial": p_exact,
}])
mcnemar_df.to_csv(f"{OUT_DIR}/table_mcnemar_sis_vs_ciss.csv", index=False)
print("\n=== McNemar's test: SIS vs CISS flags, OIS-visible subset ===")
print(mcnemar_df.to_string(index=False))
