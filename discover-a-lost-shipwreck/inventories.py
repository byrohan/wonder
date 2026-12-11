"""Join inventory coordinates in a common metre grid. No coordinates go to stdout."""
import json

import geopandas as gpd
import numpy as np
import pandas as pd
from pyproj import Transformer
from scipy.spatial import cKDTree

from fetch import CACHE

to_utm = Transformer.from_crs(4326, 32629, always_xy=True)
to_ll = Transformer.from_crs(32629, 4326, always_xy=True)


def project(frame, lon, lat):
    data = frame.copy()
    data['x'], data['y'] = to_utm.transform(data[lon].astype(float).to_numpy(),
                                           data[lat].astype(float).to_numpy())
    return data[np.isfinite(data.x) & np.isfinite(data.y)].reset_index(drop=True)


def gsi():
    g = gpd.read_file(CACHE / "gsi.zip")
    g.columns = g.columns.str.lower()
    return project(g, 'longitude', 'latitude')


def nms():
    d = json.loads((CACHE / 'nms.json').read_bytes())
    n = pd.DataFrame(row["attributes"] for row in d["features"])
    return project(n, 'DD_Long', 'DD_Lat')


def decimal(strings):
    d, m, s = strings.str.split(expand=True).items()
    return (d[1].astype(float) + m[1].astype(float)/60) * s[1].map(dict(N=1,E=1,S=-1,W=-1))


def ukho():
    # The distributed file is tab-delimited with outer quotes. Embedded quotes in
    # free text do not delineate fields. Keep dead, lifted and obstruction records.
    w = pd.read_csv(CACHE / 'wrecks.raw', compression='zip', sep='\t', quoting=3,
                    dtype=str, keep_default_na=False)
    for k in ['latitude', 'longitude']:
        w[k] = decimal(w[k].str.strip('"'))
    w = w[w.latitude.between(48,57) & w.longitude.between(-16,-3)].copy()
    for k in w.columns.difference(['latitude', 'longitude']):
        w[k] = w[k].str.slice(1, -1).str.strip()
    return project(w, 'longitude', 'latitude')


def xy(d):
    return d[['x','y']].to_numpy(float)


def nearest(src, dst):
    return cKDTree(xy(dst)).query(xy(src))


if __name__ == '__main__':
    g, n, u = gsi(), nms(), ukho()
    print("GSI, NMS, regional UKHO", len(g), len(n), len(u))
    for name, frame in [('NMS', n), ('UKHO', u)]:
        d, idx = nearest(g, frame)
        print(name, 'GSI nearest counts (cumulative)', {r:int((d<=r).sum()) for r in [25,50,100,200,500,1000]})
