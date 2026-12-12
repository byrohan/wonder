"""Read full-resolution public visualization products. No pre-processed masks."""
from pathlib import Path
from hashlib import file_digest
from zipfile import ZipFile
import subprocess, shutil
ROOT = Path('cache')
URL='https://files.ausseabed.gov.au/survey/MH370-Phase2-SOnarImagery-Backscatter-5m-2018.zip'
# Fingerprints also reported by Cobalt, Wonder R4
FILES=dict(auv='6c55163137c03da934b8cd9eaba8864058db876aa48533e5012fb39d60f27374',
           tow='0a7c1589208fb059a9a4e09fdaf671a930c2fec04929f752da55cc5c51218754',
           dhj='3a2aca95b084cb0960a5126247d2f0c23673930b8c4f7a76a48098e815a85055',
           gp='2d645bb83c4608d721b708b2a96093286c006ccf9219b2a43d307afe9b2858f1')
def verify(path,h):
    with path.open('rb') as f:
        if file_digest(f, 'sha256').hexdigest()!=h: raise ValueError(path)
def fetch():
    ROOT.mkdir(exist_ok=True)
    src=ROOT/'sea.zip'
    if any(not (ROOT/f'{k}.tif').exists() for k in FILES):
        if not src.exists() or src.stat().st_size!=5741836074:
            subprocess.run(['curl','-fLsS','--retry','3','-C','-','-o',str(src),URL],check=True)
        if src.stat().st_size!=5741836074: raise ValueError('Unexpected release')
        with ZipFile(src) as z:
            members=sorted([i for i in z.infolist() if i.filename.lower().endswith('.zip')],key=lambda m:m.header_offset)
            for (k,h),m in zip(FILES.items(),members,strict=True):
                dest=ROOT/f'{k}.tif'
                if dest.exists(): continue
                with z.open(m) as u, ZipFile(u) as zi:
                    a,=[i for i in zi.infolist() if i.filename.lower().endswith('.tif')]
                    if a.file_size>5_500_000_000: raise ValueError(a)
                    print(k,a.filename,a.file_size,flush=True)
                    with zi.open(a) as f, dest.with_suffix('.part').open('wb') as out:
                        shutil.copyfileobj(f,out,2**20)
                    verify(dest.with_suffix('.part'),h)
                    dest.with_suffix('.part').rename(dest)
    for k,h in FILES.items(): verify(ROOT/f'{k}.tif',h)
    src.unlink(missing_ok=True)
    print('Verified four GA mosaics')
if __name__=='__main__':
    fetch()
