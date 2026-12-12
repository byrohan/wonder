"""Common metric projection and public layer helpers."""
import csv
from functools import lru_cache

from pyproj import Transformer
import shapely as s
from shapely.geometry import shape, Polygon
from sources import LAYER, features, OUT

# Ellipsoidal Lambert azimuthal equal-area, centered on the study area
CRS = "+proj=laea +lat_0=-36 +lon_0=91 +datum=WGS84 +units=m +type=crs"
fwd = Transformer.from_crs("EPSG:4326", CRS, always_xy=True)
inv = Transformer.from_crs(CRS, "EPSG:4326", always_xy=True)

def projected(g):
    return s.transform(g, fwd.transform, interleaved=False)

def geographic(g):
    return s.transform(g, inv.transform, interleaved=False)

def clean(g):
    return s.make_valid(g, method="structure", keep_collapsed=False) if not g.is_valid else g

@lru_cache(maxsize=12)
def load(name):
    geos = [clean(projected(shape(f["geometry"]))) for f in features(name)]
    return s.union_all(geos) if len(geos)>1 else geos[0]

def gaps():
    return list(projected(shape(features(LAYER+"gaps")[0]["geometry"])).geoms)

def arc():
    return projected(shape(features("arc7")[0]["geometry"]))

def solid(g):
    """Fill holes, also handling coverage islands within holes."""
    return s.union_all([Polygon(p.exterior) for p in s.get_parts(g)])

def write_csv(name, rows):
    OUT.mkdir(exist_ok=True)
    with (OUT/name).open("w",newline="") as handle:
        writer=csv.DictWriter(handle, fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
