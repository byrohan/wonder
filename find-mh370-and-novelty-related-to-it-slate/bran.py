"""Read coordinates only from the four published CSIRO Part IV KMZs and indexed panels."""
from io import BytesIO
from zipfile import ZipFile
import xml.etree.ElementTree as ET
from functools import lru_cache

import numpy as np
from pyproj import Transformer

from acquire import D, R, sha, fetch

REPORT='https://web.archive.org/web/20190406200453id_/https://www.atsb.gov.au/media/5773567/mh370_ocean_driftiv_oct2017.pdf'
REPORT_SHA='cfdea1884fdff1731cb2e6eed5f54eac7b7a6ea0df0317e7643f9ea3b72c9b05'
BASE='http://www.marine.csiro.au/%7Egriffin/MH370/kmz/'
FILES={
    (15,'1.2'):('20211130190100','b00a6ef51c050f64c46fc804ada24fa9d122c82c616d949cbd50d8647f9381d1'),
    (15,'3'):('20211129025023','3521269f85bf040c37794c8e2175ec39303061ccd8851e5bdd736a7a5d974b3e'),
    (16,'1.2'):('20211127223943','616101b58229a24778798e6a50c9672271cf311a9e4b4fe0db99bd80f672badf'),
    (16,'3'):('20211130190108','a229abff3549365915079ee354094dba4a1c86658bac701e6dae845b8488cbfe')}
SCALE=Transformer.from_crs(4326,'+proj=aeqd +lon_0=97.86 +lat_0=-30.5 +ellps=WGS84 +units=km',always_xy=True)


@lru_cache(None)
def raw(model,wind):
    stamp,digest=FILES[model,wind]
    filename=f'br{model}_nonflap_{wind}pc_rw2_305979.kmz'
    url=f'https://web.archive.org/web/{stamp}id_/'+BASE+filename
    b=fetch(filename,url,expected=digest,delay=3)
    with ZipFile(BytesIO(b)) as z:
        member,=z.infolist()
        assert member.file_size<2_000_000 and member.filename.endswith('.kml')
        tree=ET.fromstring(z.read(member))
    result=[]
    expected=np.r_[1/24,np.arange(33)+.5]
    for g in tree.findall('.//{*}Track'):
        t=np.array([np.datetime64(x.text.rstrip('Z')) for x in g.findall('{*}when')])
        assert np.allclose((t-np.datetime64('2014-03-08T00'))/np.timedelta64(1,'D'),expected)
        result.append([[float(u) for u in x.text.split()[:2]] for x in g.findall('{*}coord')])
    a=np.asarray(result)
    assert a.shape==(199,34,2)
    return a


def local(q):
    return np.stack(SCALE.transform(q[...,0],q[...,1]),axis=-1)


@lru_cache(None)
def panel(model,j):
    import pymupdf
    from PIL import Image
    b=fetch('iv.pdf',REPORT,expected=REPORT_SHA,delay=3)
    with pymupdf.open(stream=b,filetype='pdf') as doc:
        im=doc[model-6].get_images()[j]
        obj=doc.extract_image(im[0])
    a=np.asarray(Image.open(BytesIO(obj['image'])).convert('RGB')).astype(float)
    assert a.shape[0]==398 and a.shape[1] in (480,481)
    return a


def sample(model,wind,t):
    # Day t=0 is midnight March 8 UTC, first fix at 01 UTC, then noon.
    arr=raw(model,wind)
    k=int(np.floor(t+.5))
    assert 1<=k<33
    f=t+.5-k
    return arr[:,k]*(1-f)+arr[:,k+1]*f


if __name__=='__main__':
    for key in FILES:
        a=raw(*key)
        print(key,a.shape,'mean launch',a[:,0].mean(0),'March 29 noon',a[:,22].mean(0))
    for m in (15,16):
        for j in range(6):
            panel(m,j)
