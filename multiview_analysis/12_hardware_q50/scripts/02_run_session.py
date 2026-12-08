"""Step 2: run one built session on Q50 (uses QPU time).

For each reference, one job (or several chunks) contains: the reference repeated --ref-reps
times, its mutants and its controls, in a seeded random order, so that all of them run under the
same calibration. Every job ID is logged as soon as it exists. The script is resumable: chunks
whose result file already exists are skipped, and a job that was submitted but never saved (for
example because the Slurm job ended) is collected by its job ID instead of being paid for again.

python scripts/02_run_session.py --session PILOT --shots 4000
python scripts/02_run_session.py --session S1 --shots 4000
"""
import argparse, datetime, json, os, random, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import q50_common as C
from qiskit import qpy

ap = argparse.ArgumentParser()
ap.add_argument("--session", required=True)
ap.add_argument("--shots", type=int, default=4000)
ap.add_argument("--ref-reps", type=int, default=8)
ap.add_argument("--chunk", type=int, default=100, help="max circuits per job")
ap.add_argument("--refs", default="", help="subset of the built references (comma-separated)")
ap.add_argument("--seed", type=int, default=7)
ap.add_argument("--retries", type=int, default=5)
ap.add_argument("--no-calibration-wait", action="store_true",
                help="do not pause during the Q50 calibration windows (04:45-07:15 and 16:15-18:45 UTC)")
ap.add_argument("--url"); ap.add_argument("--device", default="q50")
a = ap.parse_args()

S = os.path.join(C.RESULTS, a.session)
if not os.path.isdir(S):
    raise SystemExit(f"Session {a.session} not built. Run 01_build_session.py first.")
LOG = os.path.join(S, "run_log.jsonl")
OUT = os.path.join(S, "raw"); os.makedirs(OUT, exist_ok=True)

# Calibration windows from the VTT documentation; submissions are rejected during them.
WINDOWS = [((4, 40), (7, 20)), ((16, 10), (18, 50))]

def wait_for_calibration():
    if a.no_calibration_wait:
        return
    while True:
        t = datetime.datetime.now(datetime.timezone.utc)
        m = t.hour * 60 + t.minute
        inside = [(s, e) for s, e in WINDOWS if s[0] * 60 + s[1] <= m < e[0] * 60 + e[1]]
        if not inside:
            return
        end = inside[0][1]; left = end[0] * 60 + end[1] - m
        C.log(LOG, {"step": "calibration_window_wait", "minutes": left})
        time.sleep(60 * min(left, 10))

def sha(path):
    import hashlib
    return hashlib.sha256(open(path, "rb").read()).hexdigest()[:16]

backend, url, src = C.get_backend(a.url, a.device)
try:
    import qiskit
    qv = qiskit.__version__
except Exception:
    qv = "?"
C.log(LOG, {"step": "provenance", "qiskit": qv, "manifest_sha256": sha(os.path.join(C.DATA, "manifest.csv")),
            "scripts_sha256": {f: sha(os.path.join(C.HERE, f)) for f in sorted(os.listdir(C.HERE)) if f.endswith(".py")}})
built = sorted(f[:-4] for f in os.listdir(S) if f.endswith(".qpy"))
refs = a.refs.split(",") if a.refs else built
C.log(LOG, {"step": "start", "session": a.session, "shots": a.shots, "ref_reps": a.ref_reps,
            "references": refs, "backend": getattr(backend, "name", "?")})

def pending_jobs():
    """Jobs that were submitted but whose result was never saved (e.g. the Slurm job was killed)."""
    pend = {}
    if os.path.exists(LOG):
        for line in open(LOG):
            try:
                d = json.loads(line)
            except ValueError:
                continue
            key = (d.get("reference"), d.get("chunk"))
            if d.get("step") == "submitted":
                pend[key] = d["job_id"]
            elif d.get("step") == "done":
                pend.pop(key, None)
    return pend


def wait_result(job, rid, ci):
    """Wait for one job. Re-polls the same job on errors instead of paying for a new one."""
    last = None
    for poll in range(1, 7):
        try:
            return job.result()
        except Exception as e:
            last = e
            status = None
            try:
                status = str(job.status())
            except Exception:
                pass
            C.log(LOG, {"step": "result_retry", "reference": rid, "chunk": ci, "job_id": job.job_id(),
                        "poll": poll, "status": status, "error": repr(e)})
            if status and any(s in status.upper() for s in ("FAIL", "CANCEL", "ERROR")):
                break
            time.sleep(60 * poll)
    raise RuntimeError(f"no result for job {job.job_id()}: {last!r}")


def save(out, rid, ci, names, job, res, t0, recovered=False):
    counts = res.get_counts()
    if isinstance(counts, dict):
        counts = [counts]
    if len(counts) != len(names):
        raise RuntimeError(f"{len(counts)} results for {len(names)} circuits")
    totals = [sum(c.values()) for c in counts]
    meta = C.result_metadata(job, res)
    json.dump({"session": a.session, "reference": rid, "chunk": ci, "shots": a.shots,
               "submitted_utc": t0, "finished_utc": C.now(), "circuit_ids": names,
               "counts": counts, "shot_totals": totals, "recovered": recovered, "meta": meta},
              open(out, "w"), default=str)
    C.log(LOG, {"step": "done", "reference": rid, "chunk": ci, "job_id": job.job_id(), "recovered": recovered,
                "min_shots": min(totals), "calibration_fields": meta.get("calibration_fields")})


pend = pending_jobs()
for rid in refs:
    with open(os.path.join(S, f"{rid}.qpy"), "rb") as f:
        circs = qpy.load(f)
    ref = [c for c in circs if c.name.endswith("__REF")][0]
    items = []
    for k in range(a.ref_reps):
        c = ref.copy(); c.name = f"{ref.name}__rep{k}"; items.append(c)
    items += [c for c in circs if not c.name.endswith("__REF")]
    random.Random(f"{a.seed}-{rid}").shuffle(items)
    chunks = [items[i:i + a.chunk] for i in range(0, len(items), a.chunk)]
    for ci, chunk in enumerate(chunks):
        out = os.path.join(OUT, f"{rid}__chunk{ci}.json")
        if os.path.exists(out):
            C.log(LOG, {"step": "skip_existing", "file": os.path.basename(out)}); continue
        names = [c.name for c in chunk]
        # 1. a job from an earlier, interrupted run: collect it instead of paying again
        if (rid, ci) in pend:
            jid = pend[(rid, ci)]
            try:
                job = backend.retrieve_job(jid)
                res = wait_result(job, rid, ci)
                save(out, rid, ci, names, job, res, "earlier run", recovered=True)
                continue
            except Exception as e:
                C.log(LOG, {"step": "recover_failed", "reference": rid, "chunk": ci, "job_id": jid, "error": repr(e)})
        # 2. new submission
        for attempt in range(1, a.retries + 1):
            wait_for_calibration()
            job = None
            try:
                t0 = C.now()
                job = backend.run(chunk, shots=a.shots)
                C.log(LOG, {"step": "submitted", "reference": rid, "chunk": ci, "n": len(chunk),
                            "job_id": job.job_id(), "attempt": attempt})
                res = wait_result(job, rid, ci)
                save(out, rid, ci, names, job, res, t0)
                break
            except Exception as e:
                C.log(LOG, {"step": "error", "reference": rid, "chunk": ci, "attempt": attempt,
                            "job_id": job.job_id() if job is not None else None, "error": repr(e)})
                time.sleep(min(600, 60 * attempt))
        else:
            C.log(LOG, {"step": "gave_up", "reference": rid, "chunk": ci})

missing = [f"{rid}__chunk" for rid in refs
           if not any(f.startswith(rid + "__chunk") for f in os.listdir(OUT))]
C.log(LOG, {"step": "session_finished", "references_without_results": missing})
