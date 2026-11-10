"""PANTHER overrepresentation client mirroring backend/src/workflow.py get_overrepresentation.

Politeness: one gene list per request, strictly sequential (each call waits for the previous response;
no fixed delay) between
requests with no bursts (tracked across processes via a timestamp file). On any HTTP 429 or 5xx
the client backs off and widens the interval to 5 s for the rest of the run (persisted in a flag
file). Disk cache keyed by sha256(sorted gene list, dataset, test, correction); cache hits make
no network call. Every HTTP request (including retries) is appended to _calls.jsonl.
"""
import datetime
import hashlib
import json
import time

import httpx

from common import OUT

PANTHER_OVERREP_URL = "https://pantherdb.org/services/oai/pantherdb/enrich/overrep"
ANNOT_DATASET = "ANNOT_TYPE_ID_PANTHER_PATHWAY"
CORRECTION = "FDR"
TEST_TYPE = "FISHER"
BASE_SPACING_S = 0.0  # sequential calls, no fixed delay
WIDE_SPACING_S = 5.0
MAX_ATTEMPTS = 6
CACHE_DIR = OUT / "step4" / "cache"
LAST_CALL_FILE = CACHE_DIR / "_last_call_epoch.txt"
WIDEN_FLAG = CACHE_DIR / "_widened_to_5s.txt"
CALL_LOG = CACHE_DIR / "_calls.jsonl"


def cache_key(genes: list[str], dataset=ANNOT_DATASET, test=TEST_TYPE, correction=CORRECTION) -> str:
    blob = json.dumps({"genes": sorted(set(genes)), "dataset": dataset, "test": test, "correction": correction},
                      separators=(",", ":"))
    return hashlib.sha256(blob.encode()).hexdigest()


def spacing() -> float:
    return WIDE_SPACING_S if WIDEN_FLAG.exists() else BASE_SPACING_S


def _wait_for_slot() -> None:
    try:
        last = float(LAST_CALL_FILE.read_text())
    except (FileNotFoundError, ValueError):
        last = 0.0
    delay = last + spacing() - time.time()
    if delay > 0:
        time.sleep(delay)


def _widen(reason: str) -> None:
    if not WIDEN_FLAG.exists():
        WIDEN_FLAG.write_text(f"{datetime.datetime.now().astimezone().isoformat(timespec='seconds')} {reason}\n")


def true_call_count() -> int:
    return sum(1 for _ in CALL_LOG.open(encoding="utf-8")) if CALL_LOG.exists() else 0


PANTHER_GENEINFO_URL = "https://pantherdb.org/services/oai/pantherdb/geneinfo"


def geneinfo(genes: list[str], label: str) -> tuple[dict, bool]:
    """PANTHER geneinfo, as backend/src/panther.py get_panther_info (one batch, <= 1000 IDs). Cached, paced, logged."""
    if len(genes) > 1000:
        raise ValueError("backend batch size is 1000 IDs per geneinfo call")
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    key = "geneinfo_" + hashlib.sha256(json.dumps(sorted(set(genes))).encode()).hexdigest()
    path = CACHE_DIR / f"{key}.json"
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))["response"], True
    _wait_for_slot()
    started = datetime.datetime.now().astimezone().isoformat(timespec="seconds")
    status = None
    try:
        with httpx.Client(timeout=120.0) as client:
            resp = client.post(PANTHER_GENEINFO_URL, data={"geneInputList": ",".join(genes), "organism": "9606"})
        status = resp.status_code
        resp.raise_for_status()
        data = resp.json()
        path.write_text(json.dumps({"key": key, "label": label, "requested": started, "genes": genes,
                                    "response": data}), encoding="utf-8")
        return data, False
    finally:
        LAST_CALL_FILE.write_text(str(time.time()))
        with CALL_LOG.open("a", encoding="utf-8") as fh:
            fh.write(json.dumps({"time": started, "label": label, "key": key, "attempt": 1,
                                 "status": status, "n_genes": len(genes), "endpoint": "geneinfo"}) + "\n")


def overrep(genes: list[str], label: str, dataset: str = ANNOT_DATASET) -> tuple[dict, bool]:
    """Return (PANTHER JSON, from_cache). Payload is exactly the backend's (dataset: annotDataSet, default pathways)."""
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    key = cache_key(genes, dataset)
    path = CACHE_DIR / f"{key}.json"
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))["response"], True
    if not genes:
        return {"results": {"result": []}}, False  # backend short-circuit, no call

    payload = {
        "geneInputList": ",".join(genes),
        "annotDataSet": dataset,
        "organism": "9606",
        "mappedInfo": "COMP_LIST",
        "correction": CORRECTION,
        "enrichmentTestType": TEST_TYPE,
    }
    err = None
    for attempt in range(1, MAX_ATTEMPTS + 1):
        _wait_for_slot()
        started = datetime.datetime.now().astimezone().isoformat(timespec="seconds")
        status = None
        try:
            with httpx.Client(timeout=120.0) as client:
                resp = client.post(PANTHER_OVERREP_URL, data=payload,
                                   headers={"Content-Type": "application/x-www-form-urlencoded"})
            status = resp.status_code
            if status == 429 or status >= 500:
                _widen(f"HTTP {status} on {label}")
            resp.raise_for_status()
            data = resp.json()
            if isinstance(data.get("search"), dict) and data["search"].get("error"):
                raise RuntimeError(f"PANTHER error: {data['search']['error']}")
            path.write_text(json.dumps({"key": key, "label": label, "requested": started,
                                        "payload_meta": {k: v for k, v in payload.items() if k != "geneInputList"},
                                        "genes": genes, "response": data}), encoding="utf-8")
            return data, False
        except (httpx.HTTPError, ValueError, RuntimeError) as exc:
            err = exc
            if status is None:  # network-level failure: treat like a server problem
                _widen(f"{type(exc).__name__} on {label}")
            time.sleep(min(300, 15 * 2 ** (attempt - 1)))
        finally:
            LAST_CALL_FILE.write_text(str(time.time()))
            with CALL_LOG.open("a", encoding="utf-8") as fh:
                fh.write(json.dumps({"time": started, "label": label, "key": key, "attempt": attempt,
                                     "status": status, "n_genes": len(genes)}) + "\n")
    raise RuntimeError(f"PANTHER failed after {MAX_ATTEMPTS} attempts for {label}: {err}")
