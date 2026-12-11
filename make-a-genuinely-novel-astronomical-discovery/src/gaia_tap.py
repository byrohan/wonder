"""Minimal anonymous client for the ESA Gaia archive TAP service.

Sync queries are capped by the archive at 2000 rows; async jobs go up to
3 million rows for anonymous users. Everything here is anonymous and free.
"""
import io
import sys
import time
import xml.etree.ElementTree as ET

import pandas as pd
import requests

TAP = "https://gea.esac.esa.int/tap-server/tap"


def sync(query, timeout=300):
    """Run a synchronous ADQL query, return a DataFrame (max 2000 rows)."""
    r = requests.post(
        f"{TAP}/sync",
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query},
        timeout=timeout,
    )
    if r.status_code != 200 or r.text.lstrip().startswith("<"):
        raise RuntimeError(f"TAP sync failed ({r.status_code}): {r.text[:600]}")
    return pd.read_csv(io.StringIO(r.text))


def _phase(job_url):
    return requests.get(f"{job_url}/phase", timeout=60).text.strip()


def run_async(query, poll=5, max_wait=3600, verbose=True):
    """Run an asynchronous ADQL query, return a DataFrame."""
    r = requests.post(
        f"{TAP}/async",
        data={
            "REQUEST": "doQuery",
            "LANG": "ADQL",
            "FORMAT": "csv",
            "PHASE": "RUN",
            "QUERY": query,
        },
        timeout=120,
        allow_redirects=False,
    )
    job_url = r.headers.get("Location")
    if not job_url:
        raise RuntimeError(f"TAP async submit failed ({r.status_code}): {r.text[:600]}")
    job_url = job_url.replace("http://", "https://")
    t0 = time.time()
    while True:
        ph = _phase(job_url)
        if ph in ("COMPLETED", "ERROR", "ABORTED"):
            break
        if time.time() - t0 > max_wait:
            raise TimeoutError(f"job {job_url} still {ph} after {max_wait}s")
        time.sleep(poll)
    if verbose:
        print(f"[tap] {ph} in {time.time() - t0:.0f}s  {job_url}", file=sys.stderr)
    if ph != "COMPLETED":
        err = requests.get(f"{job_url}/error", timeout=60).text
        try:
            msg = " ".join(t.strip() for t in ET.fromstring(err).itertext() if t.strip())
        except ET.ParseError:
            msg = err
        raise RuntimeError(f"TAP async {ph}: {msg[:800]}")
    res = requests.get(f"{job_url}/results/result", timeout=600)
    return pd.read_csv(io.StringIO(res.text))


def columns(table):
    return sync(
        "SELECT column_name, datatype, unit, description FROM tap_schema.columns "
        f"WHERE table_name='{table}'"
    )


def healpix_range(level, pix):
    """source_id range [lo, hi) of nested HEALPix pixel `pix` at `level`."""
    shift = 35 + 2 * (12 - level)
    return pix << shift, (pix + 1) << shift


def _scan_one(select, table, where, level, pix, max_level=6):
    lo, hi = healpix_range(level, pix)
    q = f"SELECT {select} FROM {table} WHERE source_id >= {lo} AND source_id < {hi} AND {where}"
    last = None
    for attempt in range(3):
        try:
            return [run_async(q, poll=2, verbose=False)]
        except Exception as e:  # noqa: BLE001
            last = str(e)
            if "Maximum execution time" in last:
                break
            time.sleep(4 * (attempt + 1))
    if level >= max_level:
        raise RuntimeError(f"pixel {level}/{pix} failed: {last[:200]}")
    out = []
    for child in range(4):  # split into the four child pixels and retry
        out += _scan_one(select, table, where, level + 1, pix * 4 + child, max_level)
    return out


def scan_partitioned(select, table, where, level=2, workers=6, progress=True):
    """Run `SELECT select FROM table WHERE where` over the whole sky in pieces."""
    from concurrent.futures import ThreadPoolExecutor, as_completed

    npix = 12 * 4**level
    parts, done = [], 0
    with ThreadPoolExecutor(workers) as ex:
        futs = {ex.submit(_scan_one, select, table, where, level, p): p for p in range(npix)}
        for f in as_completed(futs):
            parts += f.result()
            done += 1
            if progress and done % 24 == 0:
                print(f"[scan] {done}/{npix} pixels, {sum(len(p) for p in parts)} rows", file=sys.stderr)
    return pd.concat(parts, ignore_index=True)


if __name__ == "__main__":
    q = sys.argv[1]
    df = run_async(q) if "--async" in sys.argv else sync(q)
    pd.set_option("display.width", 250, "display.max_columns", 60, "display.max_rows", 500)
    print(df.to_string())


# ---------------------------------------------------------------------------
# Partitioned scans.  The archive caps anonymous jobs at 60 s, which rules out
# whole-table scans of gaia_source.  source_id encodes the HEALPix level-12
# nested pixel in its top bits (source_id >> 35), and source_id is indexed, so
# the sky can be cut into source_id ranges that each run in a few seconds.
# ---------------------------------------------------------------------------
