"""Bounded scratch space for reading individual INFOMAR survey rasters."""
import contextlib
from pathlib import Path
import shutil
import subprocess
import tempfile
from zipfile import ZipFile

import rasterio
from pyproj import CRS, Transformer

from fetch import CACHE


def archive(survey, kind="BY"):
    archives = list(CACHE.glob(f"{kind}_{survey}_*.zip"))
    if len(archives) != 1:
        raise ValueError(f"Expected one {kind} archive for {survey}, got {len(archives)}")
    return archives[0]


@contextlib.contextmanager
def open_member(source, name):
    # Plain TIFFs inside deflated ZIPs are slow to seek. Extract just one to
    # a temporary file. Do not use the ZIP member name as a local path.
    with ZipFile(source) as z, tempfile.TemporaryDirectory(dir=CACHE) as td:
        if z.getinfo(name).file_size + sum(p.stat().st_size for p in CACHE.rglob("*") if p.is_file()) > 17e9:
            raise RuntimeError("Clear previously processed survey downloads to keep under 20 GB")
        path = Path(td) / 'grid.tif'
        with path.open('wb') as out:
            if z.getinfo(name).compress_type == 9:
                # Deflate64 requires Info-ZIP's unzip with USE_DEFLATE64.
                if name.startswith('-') or any(c in name for c in "*?["):
                    raise ValueError(name)
                subprocess.run(["unzip", "-p", str(source.absolute()), name],
                               stdout=out, check=True)
            else:
                with z.open(name) as f:
                    shutil.copyfileobj(f, out, 2**20)
        if path.stat().st_size != z.getinfo(name).file_size:
            raise ValueError("TIFF size mismatch")
        with rasterio.open(path) as r:
            # This Dublin archive has U29N in its name but stores geographic
            # WGS84 cells. Reproject the horizontal grid only. Keep original
            # depth signs and the explicit null mask. No other leg is changed.
            if source.name.startswith('BY_KRY09_02_') and max(r.res)<.001:
                with dublin_grid(r,td) as metric:
                    yield metric
            else:
                yield r


@contextlib.contextmanager
def dublin_grid(src,td):
    from rasterio.warp import calculate_default_transform,reproject,Resampling
    crs=CRS.from_wkt(src.crs.to_wkt())
    base=crs.sub_crs_list[0] if crs.is_compound else crs
    if base.to_epsg()!=4326 or src.nodata is None:
        raise ValueError('Unexpected geographic input CRS or mask')
    transform,w,h=calculate_default_transform(4326,32629,src.width,src.height,
                                             *src.bounds,resolution=2)
    if 4*w*h+sum(p.stat().st_size for p in CACHE.rglob('*') if p.is_file())>17e9:
        raise RuntimeError('Insufficient room for Dublin grid')
    dst=Path(td)/'metric.tif'
    with rasterio.open(dst,'w',driver='GTiff',width=w,height=h,count=1,dtype='float32',
                       tiled=True,compress='deflate',crs=32629,transform=transform,
                       nodata=src.nodata) as out:
        reproject(source=rasterio.band(src,1),destination=rasterio.band(out,1),
                  src_crs=4326,dst_crs=32629,src_transform=src.transform,dst_transform=transform,
                  src_nodata=src.nodata,dst_nodata=src.nodata,
                  resampling=Resampling.nearest,warp_mem_limit=64)
    with rasterio.open(dst) as result:
        yield result


def members(source):
    with ZipFile(source) as z:
        return sorted(p for p in z.namelist() if p.lower().endswith(('.tiff','.tif')))


if __name__ == '__main__':
    import sys
    import numpy as np
    for survey in sys.argv[1:]:
        source = archive(survey)
        for name in members(source):
            with open_member(source,name) as r:
                a = r.read(1, out_shape=(900,900), masked=True).compressed()
                print(name, r.shape, r.res, r.crs.to_epsg(),r.nodata, np.percentile(a,[1,50,99]).round(1),flush=True)


def projection(r):
    """Return the horizontal UTM CRS, omitting the optional vertical datum."""
    crs = CRS.from_wkt(r.crs.to_wkt())
    main = crs.sub_crs_list[0] if crs.is_compound else crs
    code = main.to_epsg()
    if code not in (32628, 32629, 32630):
        raise ValueError(f"Unsupported horizontal CRS: {main.name}")
    return code


def change(src, dst, x, y):
    if src == dst:
        return x,y
    return Transformer.from_crs(src, dst, always_xy=True).transform(x, y)
