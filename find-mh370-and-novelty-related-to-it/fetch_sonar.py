"""Resumable download of GA 5 m visualisation mosaics. Keep only TIFFs after validation."""
import argparse
from pathlib import Path
import shutil
import time
import zipfile

import requests
from sources import DATA, digest

URL = 'https://files.ausseabed.gov.au/survey/MH370-Phase2-SOnarImagery-Backscatter-5m-2018.zip'
SIZE = 5741836074
ETAG = '"1cca5764c5f86917f88596b2097eddf5-1096"'

def download():
    DATA.mkdir(exist_ok=True)
    path = DATA / 'phase2.zip'
    for i in range(12):
        start = path.stat().st_size if path.exists() else 0
        if start == SIZE:
            return path
        if start > SIZE:
            raise ValueError("Unexpected local size")
        try:
            headers = {'If-Match': ETAG, 'Range':f'bytes={start}-'}
            with requests.get(URL, stream=True, headers=headers, timeout=(15,120)) as res:
                res.raise_for_status()
                if res.status_code != 206 or res.headers.get('Content-Range') != f'bytes {start}-{SIZE-1}/{SIZE}':
                    raise ValueError("Server no longer offers expected asset or byte range")
                print("Downloading from byte",start,flush=True)
                with path.open("ab") as handle:
                    last = time.monotonic()
                    for block in res.iter_content(2**20):
                        handle.write(block)
                        if time.monotonic() - last > 25:
                            print(f"{handle.tell()/SIZE:.1%}", flush=True)
                            last = time.monotonic()
            if path.stat().st_size == SIZE:
                return path
        except requests.RequestException as e:
            print(e, flush=True)
        time.sleep(min(120, 4*2**i))
    raise RuntimeError("Download failed. Re-run to resume.")

# Assigned by the order of the four nested archives. These fixed names avoid trusting
# remote path components. Each nested ZIP contains just one raster of interest.
NAMES = ["auv","deeptow","dhj","gophoenix"]

SHA256 = {'auv.tif': '6c55163137c03da934b8cd9eaba8864058db876aa48533e5012fb39d60f27374', 'deeptow.tif': '0a7c1589208fb059a9a4e09fdaf671a930c2fec04929f752da55cc5c51218754', 'dhj.tif': '3a2aca95b084cb0960a5126247d2f0c23673930b8c4f7a76a48098e815a85055', 'gophoenix.tif': '2d645bb83c4608d721b708b2a96093286c006ccf9219b2a43d307afe9b2858f1'}

def paths():
    return [DATA/(name + ".tif") for name in NAMES]

def extract(path):
    with zipfile.ZipFile(path) as z:
        items = sorted((f for f in z.infolist() if f.filename.lower().endswith(".zip")),key=lambda f:f.header_offset)
        if len(items)!=4:
            raise ValueError("Unexpected sonar archive")
        for info,dest in zip(items,paths()):
            print(info.filename,info.file_size,info.header_offset, flush=True)
            if dest.exists():
                continue
            if info.file_size>4_500_000_000:
                raise ValueError("Unexpected inner size")
            with z.open(info) as f, zipfile.ZipFile(f) as inner:
                item, = [i for i in inner.infolist() if i.filename.lower().endswith(".tif")]
                print("Extracting",item.filename,item.file_size, flush=True)
                if item.file_size>5_500_000_000:
                    raise ValueError("Unexpected image size")
                tmp = dest.with_suffix(".part")
                with inner.open(item) as image, tmp.open("wb") as out:
                    shutil.copyfileobj(image,out,2**20)
                tmp.replace(dest)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--keep-archive',action='store_true')
    args=parser.parse_args()
    path = DATA / 'phase2.zip'
    if not all(p.exists() for p in paths()):
        extract(download())
    for p in paths():
        if digest(p)!=SHA256[p.name]:
            raise ValueError("Unexpected SHA256: "+p.name)
        print(p.name,"verified",flush=True)
    if not args.keep_archive:
        path.unlink(missing_ok=True)

if __name__=="__main__":
    main()
