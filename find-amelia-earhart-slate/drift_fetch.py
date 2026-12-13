"""Stream the fixed September 2023 NOAA GDP 6 h archive into a regional cache.

Full trajectories need not fit into RAM. Read the two spatial arrays first
and only request observation data for chunks intersecting the study window.
Public data, no account required. Downloads are serial and resumable.
"""
from pathlib import Path
import hashlib
import json
import math
import os
import time
import subprocess
import numpy as np
from numcodecs import Blosc

BASE = "https://noaa-oar-hourly-gdp-pds.s3.amazonaws.com/experimental/gdp6h_ragged_sep23.zarr/"
META_SHA256 = "f8840f3feae5eacbcdab9852db9144f260ac85615d656ff8700ca82e446b6702"
ROOT = Path(os.environ.get("GDP_ROOT", "sources/gdp"))
MANIFEST = Path(__file__).with_name("gdp.sha256")
OBS = ["lat", "lon", "time", "drogue_status", "err_lat", "err_lon"]
TRAJ = ["id","rowsize","DrogueCenterDepth","typedeath","start_date","end_date"]
next_request = 0.0


def retrieve(key):
    global next_request
    filename = ROOT / "zarr" / key
    if not filename.exists():
        filename.parent.mkdir(exist_ok=True,parents=True)
        part = filename.parent / (filename.name+".part")
        time.sleep(max(0., next_request-time.monotonic()))
        subprocess.run(["curl", "--fail", "--silent", "--show-error", "--max-time", "60",
                        "--retry", "4", "--retry-delay", "5", "--max-filesize", "4000000",
                        "--output", str(part), BASE+key],check=True)
        part.replace(filename)
        next_request = time.monotonic()+1.0
    return filename.read_bytes()


def fetch():
    raw = retrieve(".zmetadata")
    assert hashlib.sha256(raw).hexdigest()==META_SHA256
    meta = json.loads(raw)["metadata"]
    print(meta[".zattrs"]["history"], flush=True)
    hashes = {}

    last_block = {}

    def read(key,i=0):
        if key in last_block and last_block[key][0] == i:
            return last_block[key][1]
        desc = meta[key+"/.zarray"]
        size, stride = desc["shape"][0], desc["chunks"][0]
        assert desc["compressor"]["id"]=="blosc" and not desc["filters"]
        raw = retrieve(f"{key}/{i}")
        hashes.setdefault(key,hashlib.sha256()).update(raw)
        block = np.frombuffer(Blosc().decode(raw),dtype=desc["dtype"])
        assert len(block)==stride
        block = block[:min(stride,size-stride*i)]
        last_block[key] = (i, block)
        return block

    def section(key, lo, hi):
        stride = meta[key+"/.zarray"]["chunks"][0]
        a,b = lo//stride, (hi-1)//stride
        values = np.concatenate([read(key,j) for j in range(a,b+1)])
        return values[lo-a*stride:hi-a*stride]

    traj = {k:read(k) for k in TRAJ}
    end = np.cumsum(traj["rowsize"], dtype=np.int64)
    desc = meta["lat/.zarray"]
    size, step = desc["shape"][0], desc["chunks"][0]
    assert end[-1]==size
    assert all(
               meta[k+"/.zarray"]["shape"] == [size] for k in OBS)
    arrays = {k:[] for k in OBS+["obs","row"]}
    count = math.ceil(size/step)
    for i in range(count):
        lat,lon = read("lat",i),read("lon",i)
        # Centre a wide extraction box on the dateline. Never join across gaps.
        keep = (lat>=-16)&(lat<=20)&(lon%360>=150)&(lon%360<=210)
        if np.any(keep):
            idx = step*i + np.flatnonzero(keep)
            arrays["obs"].append(idx)
            arrays["row"].append(np.searchsorted(end,idx,side="right"))
            arrays["lat"].append(lat[keep])
            arrays["lon"].append(lon[keep]%360)
            for k in OBS[2:]:
                arrays[k].append(section(k,step*i,step*i+len(lat))[keep])
        if (i+1)%8 == 0 or i==0 or i==count-1:
            print(time.strftime("%Y-%m-%d %H:%M:%S"),i+1,"/",count,
                  "regional obs",sum(map(len,arrays["obs"])),flush=True)
    digest = "".join(f"{hashes[k].hexdigest()}  {k}\n" for k in sorted(hashes))
    (ROOT/"gdp.sha256").write_text(digest)
    if MANIFEST.is_file() and digest != MANIFEST.read_text():
        raise ValueError("NOAA archive differs from study version")
    np.savez_compressed(ROOT/"region.npz", **traj, **{k:np.concatenate(v) for k,v in arrays.items()})
    print("saved",ROOT/"region.npz",flush=True)


if __name__=="__main__":
    fetch()
