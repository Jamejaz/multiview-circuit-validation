"""Shared helpers for the RQ5 hardware runs on VTT Q50 (LUMI)."""
import csv, datetime, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
DATA = os.path.join(PKG, "data")
RESULTS = os.path.join(PKG, "results")

# Environment variables that may hold the Q50 server URL. The CSC documentation names the
# variable per device ("Runtime identifiers" on the Q50 page); the first one that is set is used.
URL_ENV_CANDIDATES = ["Q50_CORTEX_URL", "CORTEX_URL", "IQM_SERVER_URL", "IQM_CORTEX_URL"]


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def log(path, record):
    """Append one JSON line (job IDs etc. cannot be listed later on Q50, so keep everything)."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    record = dict(record, logged_utc=now())
    with open(path, "a") as f:
        f.write(json.dumps(record, default=str) + "\n")
    print(json.dumps(record, default=str), flush=True)


def server_url(explicit=None):
    if explicit:
        return explicit, "argument"
    for name in URL_ENV_CANDIDATES:
        if os.getenv(name):
            return os.getenv(name), name
    raise SystemExit("No server URL found. Set --url or one of: " + ", ".join(URL_ENV_CANDIDATES)
                     + ". Run 00_check_env.py to list the variables set by the module.")


def get_backend(url=None, device="q50"):
    if os.getenv("Q50_MOCK") == "1":
        # Dry run without QPU time: a noisy local simulator with a 6 x 9 square lattice and
        # the Q50 native gates (r = PRX, cz). Used only to test the pipeline.
        from qiskit.providers.fake_provider import GenericBackendV2
        from qiskit.transpiler import CouplingMap
        b = GenericBackendV2(54, basis_gates=["r", "cz", "measure"], coupling_map=CouplingMap.from_grid(6, 9), seed=1)
        return b, "mock", "Q50_MOCK"
    from iqm.qiskit_iqm import IQMProvider
    u, src = server_url(url)
    try:
        provider = IQMProvider(u, quantum_computer=device)
    except TypeError:  # older qiskit-on-iqm without the quantum_computer argument
        provider = IQMProvider(u)
    backend = provider.get_backend()
    return backend, u, src


def read_manifest():
    with open(os.path.join(DATA, "manifest.csv")) as f:
        return list(csv.DictReader(f))


def load_qasm(row):
    from qiskit import QuantumCircuit
    qc = QuantumCircuit.from_qasm_file(os.path.join(DATA, row["qasm"]))
    qc.name = row["circuit_id"]
    return qc


def find_keys(obj, needle="calibration", path=""):
    """Collect every value whose key contains `needle` anywhere in a nested structure."""
    out = {}
    if isinstance(obj, dict):
        for k, v in obj.items():
            p = f"{path}.{k}" if path else str(k)
            if needle in str(k).lower() and not isinstance(v, (dict, list)):
                out[p] = v
            out.update(find_keys(v, needle, p))
    elif isinstance(obj, list):
        for i, v in enumerate(obj[:5]):
            out.update(find_keys(v, needle, f"{path}[{i}]"))
    return out


def result_metadata(job, result):
    """Everything about the job except the counts, plus any calibration-set ID found."""
    meta = {"job_id": job.job_id()}
    try:
        d = result.to_dict()
        d = {k: v for k, v in d.items() if k != "results"}
        meta["result_header"] = d
        try:
            meta["first_result_metadata"] = {k: v for k, v in result.to_dict()["results"][0].items()
                                             if k not in ("data",)}
        except Exception:
            pass
    except Exception as e:
        meta["result_to_dict_error"] = repr(e)
    for name in ("metadata", "_metadata"):
        try:
            meta["job_" + name] = getattr(job, name)
        except Exception:
            pass
    meta["calibration_fields"] = find_keys(meta)
    return meta
