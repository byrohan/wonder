"""Retrieve observation pixels for selected Kepler systems from MAST on AWS."""
from quarters import *
import gzip

def pixels(k):
    path=D/'pixel'/str(k)
    path.mkdir(parents=True,exist_ok=True)
    for filename in keys(k,'target_pixel_files'):
        dest=path/filename.split('/')[-1]
        if dest.exists():continue
        raw=get(ROOT+filename)
        with fits.open(io.BytesIO(gzip.decompress(raw))) as hd:
            assert hd[0].header['KEPLERID']==k
            print(k,hd[0].header['QUARTER'],hd[1].data['FLUX'].shape,len(raw),flush=True)
        dest.write_bytes(raw)
        time.sleep(1.)
    return path

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('ids',type=int,nargs='+')
    for k in ap.parse_args().ids:pixels(k)
