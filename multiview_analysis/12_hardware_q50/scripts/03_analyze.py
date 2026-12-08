"""Step 3: analyze one session (no QPU time; needs only numpy).

Decision rule (self-baseline, after Yousuf and Sofi, arXiv:2611.20613): a circuit is detected on
hardware when the Jensen-Shannon distance (base 2) between its counts and the pooled reference
repeats exceeds tau, the larger of
  (a) the (1 - alpha) quantile of the finite-shot null, simulated by drawing a circuit-sized and a
      pooled-sized sample from the pooled reference distribution, and
  (b) the largest leave-one-out distance among the reference repeats (drift within the session).

python scripts/03_analyze.py --session S1
"""
import argparse, csv, glob, json, math, os, sys
from collections import defaultdict
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import q50_common as C

ap = argparse.ArgumentParser()
ap.add_argument("--session", required=True)
ap.add_argument("--alpha", type=float, default=0.01)
ap.add_argument("--boot", type=int, default=2000)
ap.add_argument("--seed", type=int, default=11)
a = ap.parse_args()
rng = np.random.default_rng(a.seed)
S = os.path.join(C.RESULTS, a.session)
TAU_IDEAL = 0.95

def jsd(p, q):
    p = p / p.sum(); q = q / q.sum(); m = 0.5 * (p + q)
    def kl(x, y):
        k = x > 0
        return float(np.sum(x[k] * np.log2(x[k] / y[k])))
    return math.sqrt(max(0.0, 0.5 * kl(p, m) + 0.5 * kl(q, m)))

def rank(x):
    x = np.asarray(x, float); o = np.argsort(x, kind="mergesort"); r = np.empty(len(x))
    xs = x[o]; i = 0
    while i < len(x):
        j = i
        while j + 1 < len(x) and xs[j + 1] == xs[i]:
            j += 1
        r[o[i:j + 1]] = 0.5 * (i + j) + 1; i = j + 1
    return r

def spearman(x, y):
    if len(x) < 3 or np.std(x) == 0 or np.std(y) == 0:
        return float("nan")
    return float(np.corrcoef(rank(x), rank(y))[0, 1])

def partial_spearman(x, y, z):
    """Spearman correlation of x and y after removing the linear effect of rank(z) from both ranks."""
    rx, ry, rz = rank(x), rank(y), rank(z)
    if np.std(rz) == 0:
        return spearman(x, y)
    A = np.vstack([rz, np.ones(len(rz))]).T
    ex = rx - A @ np.linalg.lstsq(A, rx, rcond=None)[0]
    ey = ry - A @ np.linalg.lstsq(A, ry, rcond=None)[0]
    if np.std(ex) == 0 or np.std(ey) == 0:
        return float("nan")
    return float(np.corrcoef(ex, ey)[0, 1])

def auc(pos, neg):
    pos, neg = np.asarray(pos, float), np.asarray(neg, float)
    if len(pos) == 0 or len(neg) == 0:
        return float("nan")
    r = rank(np.concatenate([pos, neg]))
    return float((r[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg)))

man = {r["circuit_id"]: r for r in C.read_manifest()}
build = {r["circuit_id"]: r for r in csv.DictReader(open(os.path.join(S, "build_manifest.csv")))}
raw = defaultdict(dict); calib = {}
for f in sorted(glob.glob(os.path.join(S, "raw", "*.json"))):
    d = json.load(open(f))
    for cid, cnt in zip(d["circuit_ids"], d["counts"]):
        raw[d["reference"]][cid] = {k.replace(" ", ""): v for k, v in cnt.items()}
    calib[os.path.basename(f)] = d["meta"].get("calibration_fields")

rows, null_info = [], {}
for rid, circ in sorted(raw.items()):
    reps = {k: v for k, v in circ.items() if "__REF__rep" in k}
    if len(reps) < 2:
        print("skip", rid, "(fewer than 2 reference repeats)"); continue
    keys = sorted({b for c in circ.values() for b in c})
    vec = {cid: np.array([c.get(b, 0) for b in keys], float) for cid, c in circ.items()}
    rep_ids = sorted(reps); pooled = sum(vec[k] for k in rep_ids)
    shots = int(round(np.mean([vec[k].sum() for k in rep_ids])))
    loo = [jsd(vec[k], pooled - vec[k]) for k in rep_ids]
    p_hat = pooled / pooled.sum()
    boot = [jsd(rng.multinomial(shots, p_hat).astype(float), rng.multinomial(int(pooled.sum()), p_hat).astype(float))
            for _ in range(a.boot)]
    q = float(np.quantile(boot, 1 - a.alpha)); tau = max(q, max(loo))
    ref_build = build[rid + "__REF"]
    # how far the device output of the reference is from its ideal output (device quality per reference)
    hw_vs_ideal = None
    try:
        from qiskit.quantum_info import Statevector
        rq = C.load_qasm(man[rid + "__REF"]).remove_final_measurements(inplace=False)
        ideal = Statevector(rq).probabilities_dict()
        iv = np.array([ideal.get(b, 0.0) for b in keys], float)
        if iv.sum() > 0.999:
            hw_vs_ideal = jsd(pooled, iv)
    except Exception as e:
        print("note: ideal comparison skipped for", rid, repr(e))
    null_info[rid] = {"shots": shots, "repeats": len(rep_ids), "boot_quantile": q, "max_loo": max(loo), "tau": tau,
                      "loo": loo, "hw_vs_ideal_JSD": hw_vs_ideal, "layout": ref_build["layout"],
                      "ref_native_2q": int(ref_build["native_2q"])}
    for cid, v in vec.items():
        if cid in reps:
            continue
        if cid not in man or cid not in build:
            print("warning: no manifest/build row for", cid); continue
        m, b = man[cid], build[cid]
        d = jsd(v, pooled)
        rows.append({"circuit_id": cid, "reference": rid, "kind": m["kind"], "operator": m["operator"],
                     "control_type": m["control_type"], "ideal_OIS": float(m["ideal_OIS"]),
                     "ideal_changed": int(m["ideal_changed"]), "ideal_identical": int(m["ideal_identical"]),
                     "SIS": m["SIS"], "CISS": m["CISS"], "GSS": m["GSS"], "EJS": m["EJS"], "GES": m["GES"], "GED": m["GED"],
                     "missed_SIS_CISS": int(m["kind"] == "mutant" and float(m["SIS"]) >= TAU_IDEAL and float(m["CISS"]) >= TAU_IDEAL),
                     "d2q": int(b["native_2q"]) - int(ref_build["native_2q"]), "d1q": int(b["native_1q"]) - int(ref_build["native_1q"]),
                     "hw_JSD": d, "tau": tau, "detected": int(d > tau)})

if not rows:
    raise SystemExit("no results to analyze yet")
with open(os.path.join(S, "per_circuit.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)

def rate(sub):
    return (sum(r["detected"] for r in sub), len(sub))

def ref_ci(sub, B=2000):
    by = defaultdict(list)
    for r in sub:
        by[r["reference"]].append(r["detected"])
    ids = list(by)
    if len(ids) < 2:
        return [float("nan"), float("nan")]
    vals = []
    for _ in range(B):
        pick = rng.choice(ids, len(ids))
        x = [d for i in pick for d in by[i]]
        vals.append(np.mean(x))
    return [float(np.quantile(vals, 0.025)), float(np.quantile(vals, 0.975))]

out = {"session": a.session, "alpha": a.alpha, "references": len(null_info), "null": null_info,
       "calibration_fields_per_chunk": calib}
mut = [r for r in rows if r["kind"] == "mutant"]; ctl = [r for r in rows if r["kind"] == "control"]
# RQ5.1 missed changes
t1 = {}
for op in sorted({r["operator"] for r in mut}):
    g = [r for r in mut if r["operator"] == op]
    ch = [r for r in g if r["ideal_changed"]]; un = [r for r in g if r["ideal_identical"]]
    t1[op] = {"n": len(g), "ideal_changed": len(ch), "detected_if_changed": rate(ch), "detected_if_identical": rate(un)}
ch_all = [r for r in mut if r["ideal_changed"]]
miss = [r for r in ch_all if r["missed_SIS_CISS"]]
out["RQ5_1"] = {"by_operator": t1, "all_changed": {"rate": rate(ch_all), "ci": ref_ci(ch_all)},
                "missed_by_SIS_and_CISS_and_changed": {"rate": rate(miss), "ci": ref_ci(miss)}}
# RQ5.2 false alarms on exactly equivalent circuits
t2 = {}
for ct in sorted({r["control_type"] for r in ctl}):
    g = [r for r in ctl if r["control_type"] == ct]
    t2[ct] = {"n": len(g), "detected": rate(g), "ci": ref_ci(g), "mean_d2q": float(np.mean([r["d2q"] for r in g])),
              "mean_d1q": float(np.mean([r["d1q"] for r in g]))}
same = [r for r in mut if r["ideal_identical"]]
out["RQ5_2"] = {"controls_by_type": t2, "controls_all": {"rate": rate(ctl), "ci": ref_ci(ctl)},
                "mutants_with_identical_ideal_output": {"rate": rate(same), "ci": ref_ci(same)}}
# RQ5.3 what tracks hardware deviation
preds = {"ideal_dev": lambda r: 1 - r["ideal_OIS"], "d2q": lambda r: r["d2q"], "d1q": lambda r: r["d1q"]}
for s in ("SIS", "CISS", "GSS", "EJS", "GES", "GED"):
    preds[s] = (lambda s: (lambda r: 1 - float(r[s]) if r[s] not in ("", None) else None))(s)
corr = {}
for name, fn in preds.items():
    sub = [r for r in rows if fn(r) is not None]
    x = np.array([fn(r) for r in sub]); y = np.array([r["hw_JSD"] for r in sub]); z = np.array([1 - r["ideal_OIS"] for r in sub])
    within = []
    for rid in {r["reference"] for r in sub}:
        idx = [i for i, r in enumerate(sub) if r["reference"] == rid]
        if len(idx) >= 5:
            v = spearman(x[idx], y[idx])
            if not math.isnan(v):
                within.append(v)
    eq = [r for r in sub if r["ideal_identical"]]
    corr[name] = {"n": len(sub), "spearman_pooled": spearman(x, y),
                  "spearman_within_ref_mean": float(np.mean(within)) if within else float("nan"),
                  "partial_spearman_given_ideal_dev": partial_spearman(x, y, z) if name != "ideal_dev" else float("nan"),
                  "AUC_detected_among_ideal_identical": auc([fn(r) for r in eq if r["detected"]],
                                                           [fn(r) for r in eq if not r["detected"]])}
out["RQ5_3"] = corr
json.dump(out, open(os.path.join(S, "summary.json"), "w"), indent=1, default=str)

# readable report
L = [f"# Session {a.session}: hardware results\n", f"References: {len(null_info)}; alpha = {a.alpha}\n",
     "## RQ5.1 Missed changes (mutants)\n", "| Operator | n | ideal changed | detected if changed | detected if identical |", "|---|---|---|---|---|"]
for op, v in t1.items():
    dc, nc = v["detected_if_changed"]; di, ni = v["detected_if_identical"]
    L.append(f"| {op} | {v['n']} | {v['ideal_changed']} | {dc}/{nc} | {di}/{ni} |")
d, n = out["RQ5_1"]["missed_by_SIS_and_CISS_and_changed"]["rate"]
L.append(f"\nMissed by SIS and CISS, ideal output changed: detected {d}/{n}, CI {out['RQ5_1']['missed_by_SIS_and_CISS_and_changed']['ci']}\n")
L += ["## Device and noise floor per reference\n", "| Reference | native CZ | tau | max LOO | hardware vs ideal JSD |", "|---|---|---|---|---|"]
for rid, v in null_info.items():
    hv = "n/a" if v["hw_vs_ideal_JSD"] is None else f"{v['hw_vs_ideal_JSD']:.3f}"
    L.append(f"| {rid} | {v['ref_native_2q']} | {v['tau']:.4f} | {v['max_loo']:.4f} | {hv} |")
L.append("")
L += ["## RQ5.2 Exactly equivalent circuits\n", "| Control | n | detected | 95% CI | mean extra native 2q | mean extra native 1q |", "|---|---|---|---|---|---|"]
for ct, v in t2.items():
    d, n = v["detected"]
    L.append(f"| {ct} | {n} | {d}/{n} | {[round(x, 3) for x in v['ci']]} | {v['mean_d2q']:.1f} | {v['mean_d1q']:.1f} |")
d, n = out["RQ5_2"]["mutants_with_identical_ideal_output"]["rate"]
L.append(f"\nMutants with identical ideal output: detected {d}/{n}\n")
L += ["## RQ5.3 Association with hardware deviation (JSD)\n", "| Predictor | n | Spearman | within-ref mean | partial (given ideal dev.) | AUC among ideal-identical |", "|---|---|---|---|---|---|"]
for k, v in corr.items():
    L.append(f"| {k} | {v['n']} | {v['spearman_pooled']:.3f} | {v['spearman_within_ref_mean']:.3f} | {v['partial_spearman_given_ideal_dev']:.3f} | {v['AUC_detected_among_ideal_identical']:.3f} |")
open(os.path.join(S, "report.md"), "w").write("\n".join(L) + "\n")
print("\n".join(L))
