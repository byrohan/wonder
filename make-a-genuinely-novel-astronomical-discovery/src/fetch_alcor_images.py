"""Fetch archival image cutouts around the Alcor companion candidate (Gaia DR4 1565090038328509696).

Sources: Pan-STARRS1 stacks (g,r,i,z,y), 2MASS Atlas (J,H,Ks), Legacy Surveys DR9 north (g,r,z).
Files are written to data/alcor/img/ (git-ignored); they are inputs for src/plot_alcor_images.py.
"""
import io, os, sys, re
import requests

RA, DEC = 201.307924, 54.996947          # Gaia DR4 position, epoch 2017.5
ALCOR = (201.306411, 54.987957)           # approximate, only used to centre cutouts
OUT = os.path.join(os.path.dirname(__file__), "..", "data", "alcor", "img")
H = {"User-Agent": "Mozilla/5.0"}


def save(url, name, params=None, timeout=180):
    path = os.path.join(OUT, name)
    if os.path.exists(path) and os.path.getsize(path) > 5000:
        print("have", name); return path
    r = requests.get(url, params=params, headers=H, timeout=timeout)
    print(name, r.status_code, len(r.content), r.headers.get("content-type"))
    if r.ok and len(r.content) > 5000:
        open(path, "wb").write(r.content); return path
    print("   body:", r.text[:200].replace("\n", " "))
    return None


def ps1(size_pix=560):
    cra, cdec = RA, (DEC + ALCOR[1]) / 2 + 0.002
    r = requests.get("https://ps1images.stsci.edu/cgi-bin/ps1filenames.py",
                     params={"ra": cra, "dec": cdec, "filters": "grizy", "type": "stack"}, headers=H, timeout=120)
    lines = r.text.strip().splitlines()
    hdr = lines[0].split()
    for ln in lines[1:]:
        row = dict(zip(hdr, ln.split()))
        save("https://ps1images.stsci.edu/cgi-bin/fitscut.cgi", f"ps1_{row['filter']}.fits",
             params={"ra": cra, "dec": cdec, "size": size_pix, "format": "fits", "red": row["filename"]})


def twomass():
    r = requests.get("https://irsa.ipac.caltech.edu/cgi-bin/2MASS/IM/nph-im_sia",
                     params={"POS": f"{RA},{DEC}", "SIZE": "0.01", "type": "at", "ds": "asky"}, headers=H, timeout=180)
    urls = sorted(set(re.findall(r"https?://[^<\s\]]+?\.fits(?:\.gz)?", r.text)))
    print("2MASS image urls:", len(urls))
    for u in urls:
        u = u.replace("&amp;", "&")
        m = re.search(r"dh=(\d+)[ns].*name=([jhk])i(\d+)\.fits", u)   # dh = observation date yymmdd
        if m:
            save(u, f"2mass_{m.group(2)}_{m.group(1)}_{m.group(3)}.fits")
        else:
            print("  skip", u)


def legacy(size=460):
    cdec = (DEC + ALCOR[1]) / 2 + 0.002
    for layer in ("ls-dr9-north", "ls-dr10", "unwise-neo7"):
        bands = "w1w2" if layer.startswith("unwise") else "grz"
        save("https://www.legacysurvey.org/viewer/fits-cutout", f"legacy_{layer}.fits",
             params={"ra": RA, "dec": cdec, "layer": layer, "pixscale": 0.262 if bands == "grz" else 1.0,
                     "size": size if bands == "grz" else 200, "bands": bands})


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    for f in (ps1, twomass, legacy):
        try:
            f()
        except Exception as e:      # keep going: any one archive may be down
            print(f.__name__, "failed:", repr(e)[:300])
