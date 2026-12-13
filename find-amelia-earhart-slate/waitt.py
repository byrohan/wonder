"""Read public SJ0902 research imagery without extracting files onto disk.

Waitt, T., D. Rissolo and M. Dessner (2015), MGDS, doi:10.1594/IEDA/314108.
Grid bounds from the same authors, doi:10.1594/IEDA/314653. CC BY-NC-SA
3.0 US. No navigational use. Read https://www.marine-geo.org/about/terms_of_use.php
and the data citations before requesting any data.
"""
import argparse
from dataclasses import dataclass
import hashlib
import io
from pathlib import Path
import shutil
import subprocess
import tarfile
import time
from xml.etree import ElementTree as ET

import numpy as np
from PIL import Image

ROOT=Path('sources/waitt')
CAT='https://www.marine-geo.org/services/xml/datafileservice.php?data_set_uid='
API='https://api.marine-geo.org/services/download/download_accept.php'
LIST=Path(__file__).with_name('waitt.sha256')
PILOT=[318984,318983,318985,318990,318979,318989,318994]
NEXT=[318998,318997,319003,319007,318973,318967,318977,318978,318976,318982,
      318981,318988,318987,318971,318972,318955,318927,318926,319024,319025]
LIMIT=202000000


def grab(path,url,cap,data=None):
    cmd=['curl','--proto','=https','--max-time','600','--max-filesize',str(cap),
         '--fail','--silent','--show-error','-o',str(path)]
    if data is not None:cmd+=['--data',data]
    subprocess.run(cmd+[url],check=True)


def catalog(uid):
    assert uid in (14108,14653)
    file=ROOT/f'{uid}.xml'
    if not file.exists():
        ROOT.mkdir(parents=True,exist_ok=True)
        grab(file.with_suffix('.tmp'),CAT+str(uid),3000000)
        file.with_suffix('.tmp').replace(file)
        time.sleep(5)
    docs=ET.parse(file)
    assert docs.find('data_set').get('data_doi')==f'10.1594/IEDA/3{uid}'
    assert docs.find('data_set/license').get('id')=='CC BY-NC-SA 3.0'
    files=docs.findall('.//file')
    assert len(files)==100
    return files


def rectangle(x):
    b=x.find('metadata/bounds')
    assert x.find('metadata').get('coordinate_type')=='UTM-1N'
    return tuple(float(b.get(k)) for k in ('west','east','south','north'))


@dataclass(frozen=True)
class Tile:
    uid:int
    name:str
    size:int
    box:tuple
    other:tuple

    @property
    def path(self):
        return ROOT/f'{self.uid}.tar'

    def locate(self,row,col):
        # Use the NW grid node as the centre of the first 1 m pixel.
        return self.box[0]+np.asarray(col),self.box[3]-np.asarray(row)

    def content(self,path=None):
        raw=readme=None
        with tarfile.open(path or self.path,mode='r:') as f:
            for m in f:
                if not m.isfile():continue
                if m.name.endswith('.tif'):
                    assert raw is None and m.size==self.size<LIMIT and Path(m.name).name==self.name
                    raw=f.extractfile(m).read()
                if m.name.endswith('README.txt'):
                    assert m.size<50000
                    readme=f.extractfile(m).read()
        assert raw is not None and len(raw)==self.size and b'314108' in readme
        key=hashlib.sha256(raw).hexdigest()
        if LIST.exists():
            keys=dict(line.split()[::-1] for line in LIST.read_text().splitlines())
            if str(self.uid) in keys and keys[str(self.uid)]!=key:
                raise ValueError('changed TIFF '+str(self.uid))
        return raw,key

    def fetch(self):
        if not self.path.exists():
            if shutil.disk_usage(ROOT).free<2_000_000_000:raise OSError('insufficient free space')
            temp=self.path.with_suffix('.part')
            data=f'purpose=Research&client=DataLink&force_download=1&data_uids={self.uid}'
            grab(temp,API,LIMIT,data)
            _,key=self.content(temp)
            temp.replace(self.path)
        else:
            _,key=self.content()
        self.path.with_suffix('.digest').write_text(f'{key}  {self.uid}\n')
        return key

    def read(self):
        raw,key=self.content()
        prev=Image.MAX_IMAGE_PIXELS
        # Public 1 m rasters are much larger than the Pillow default.
        try:
            Image.MAX_IMAGE_PIXELS=350_000_000
            with Image.open(io.BytesIO(raw),formats=['TIFF']) as im:
                assert im.mode=='L' and im.width*im.height<=350_000_000
                x,y,z,t=self.box
                if self.uid==319019:
                    # Same NW origin, but the grid catalogue extends the
                    # eastern edge by 16 m beyond the image catalogue.
                    np.testing.assert_allclose(np.subtract(self.box,self.other),
                                               [0.,16.,0.,0.],atol=1.e-7)
                    assert im.size==(16688,9417)
                    y=self.other[1]
                assert abs(im.width-y+x)<=5 and abs(im.height-t+z)<=5
                return np.asarray(im)
        finally:
            Image.MAX_IMAGE_PIXELS=prev


def inventory():
    g={x.findtext('file_info/file_name')[:-4]:rectangle(x) for x in catalog(14653)}
    tiles={}
    for x in catalog(14108):
        i=int(x.get('data_uid'))
        assert x.findtext('file_info/access')=='PUBLIC'
        name=x.findtext('file_info/file_name')
        size=int(x.find('file_info').get('data_file_size'))
        assert name.endswith('.tif') and 0<size<LIMIT
        tiles[i]=Tile(i,name,size,g[name[:-4].removesuffix('.tfw')],rectangle(x))
    assert len(tiles)==100 and sum(x.size for x in tiles.values())==8710684374
    return tiles


def ordered():
    tab=inventory()
    return list(dict.fromkeys(PILOT+NEXT+sorted(tab)))


def run(ids,interval):
    tab=inventory()
    print('TIFF count',len(ids),'compressed bytes',sum(tab[i].size for i in ids),flush=True)
    next_request=0.
    for i in ids:
        tile=tab[i]
        cached=tile.path.exists()
        if not cached:time.sleep(max(0.,next_request-time.monotonic()))
        key=tile.fetch()
        if not cached:next_request=time.monotonic()+max(interval,45.)
        print(time.strftime('%H:%M:%S'),i,tile.name,key[:12],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--research',action='store_true',required=True,help='confirm noncommercial research and review of terms')
    p.add_argument('--count',type=int,default=1)
    p.add_argument('--interval',type=float,default=145.)
    p.add_argument('--uids',nargs='+',type=int)
    a=p.parse_args()
    run(a.uids or ordered()[:a.count],a.interval)
