"""Revision check: the near-threshold shot-noise check of Section 6.3.9 restricted to effective mutants.
Input: 03_exact_behavior/finite_shots/finite_shots_existing_shot_noise_vs_exact.csv (stored replicate study joined with
the exact distributions). The rows with in_P3 == False are the non-effective mutants that the original run still contained."""
import pandas as pd, json
from pathlib import Path
H = Path(__file__).resolve().parent; A = H.parents[1]; TAU = 0.95
d = pd.read_csv(A / "03_exact_behavior/finite_shots/finite_shots_existing_shot_noise_vs_exact.csv")
pop = pd.read_csv(A / "02_populations/population_generated.tsv", sep="\t")
d = d.merge(pop[["reference_id", "operator", "severity", "mutation_status"]], on=["reference_id", "operator", "severity"], how="left")
out = {}
for lab, g in [("all_rows", d), ("effective_only", d[d.mutation_status == "EFFECTIVE"])]:
    out[lab] = {"n": len(g), "share_with_flip_among_1024_replicates": float((g.n_decision_flips > 0).mean()),
                "mean_replicate_sd": float(g.replicate_std.mean()),
                "share_8192_agrees_with_stored": float(g.high_shot_decision_matches_base.mean()),
                "exact_output_identical_to_reference": int(g.ideal_identical.sum()),
                "share_8192_agrees_with_exact": float(((g.high_shot_OIS < TAU) == (g.B_ideal < TAU)).mean()),
                "share_stored_1024_agrees_with_exact": float(((g.base_OIS < TAU) == (g.B_ideal < TAU)).mean())}
out["status_counts"] = d.mutation_status.value_counts(dropna=False).to_dict()
json.dump(out, open(H / "shot_noise_effective_only.json", "w"), indent=2); print(json.dumps(out, indent=2))
