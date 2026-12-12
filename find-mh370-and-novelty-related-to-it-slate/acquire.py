"""Serial cache for public data. All files are relative to this folder."""
import hashlib
import json
import time
from pathlib import Path

import requests

D, R = Path('data'), Path('results')
for d in (D, R):
    d.mkdir(exist_ok=True)
session = requests.Session()


def sha(b):
    return hashlib.sha256(b).hexdigest()


def fetch(name, url, *, delay=0.8, limit=160_000_000, expected=None):
    dst = D / name
    dst.parent.mkdir(parents=True, exist_ok=True)
    if not dst.exists():
        for attempt in range(4):
            time.sleep(delay if not attempt else 5*2**attempt)
            try:
                with session.get(url, timeout=(15, 75), stream=True) as r:
                    r.raise_for_status()
                    with dst.with_suffix('.partial').open('wb') as f:
                        for chunk in r.iter_content(2**18):
                            if f.tell()+len(chunk) > limit:
                                raise ValueError('oversize response')
                            f.write(chunk)
                dst.with_suffix('.partial').replace(dst)
                break
            except requests.RequestException:
                if attempt == 3:
                    raise
    b = dst.read_bytes()
    if expected and sha(b) != expected:
        raise ValueError(f'{name}: upstream data changed')
    return b


def arc():
    path = 'https://services1.arcgis.com/wfNKYeHsOyaFyPw3/arcgis/rest/services/7thArc_SingleLine/FeatureServer/0/query?where=1%3D1&outFields=%2A&outSR=4326&f=geojson'
    return json.loads(fetch('arc.json',path))


def buoys():
    url = ('https://erddap.aoml.noaa.gov/gdp/erddap/tabledap/drifter_6hour_qc.csv?'
           'ID,time,latitude,longitude,drogue_lost_date&time>=2014-03-07T00:00:00Z'
           '&time<=2014-04-03T00:00:00Z&latitude>=-42&latitude<=-10&longitude>=65&longitude<=114')
    return fetch('gdp.csv',url)


# Copernicus Marine public Zarr stores as identified by Cobalt and Butter.
OCEAN = {
    'glob': 'https://s3.waw3-1.cloudferro.com/mdl-arco-geo-037/arco/MULTIOBS_GLO_PHY_MYNRT_015_003/cmems_obs-mob_glo_phy-cur_my_0.25deg_P1D-m_202411/geoChunked.zarr',
    'g12': 'https://s3.waw3-1.cloudferro.com/mdl-arco-time-025/arco/GLOBAL_MULTIYEAR_PHY_001_030/cmems_mod_glo_phy_my_0.083deg_P1D-m_202311/timeChunked.zarr'
}


def zget(model, key):
    return fetch(model+'/'+key,OCEAN[model]+'/'+key,limit=6_000_000)


def inventory():
    print('Arc', str(arc())[:250])
    print('GDP', buoys()[:255])


if __name__ == '__main__':
    inventory()
