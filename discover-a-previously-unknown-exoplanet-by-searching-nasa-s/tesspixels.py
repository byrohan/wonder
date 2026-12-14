"""Independent check of challenge report R11. Grab SPOC 2 minute pixel time series."""
from future import *
TIC=146282666

def fetch_tp(tic):
    root=D/'tesspixels';root.mkdir(exist_ok=True)
    for row in sorted(caom([tic]),key=lambda x:x['sequence_number']):
        if row['t_exptime']!=120 or not row['dataURL'].endswith('_lc.fits'):continue
        url=row['dataURL'].replace('_lc.fits','_tp.fits')
        dest=root/url.split('/')[-1]
        if dest.exists():continue
        print(url,flush=True)
        cmd=['curl','-fsSL','--retry','2','--max-time','240','-o',str(dest)+'.tmp','https://mast.stsci.edu/api/v0.1/Download/file?uri='+url]
        subprocess.run(cmd,check=True)
        with fits.open(str(dest)+'.tmp') as f:
            assert f[0].header['TICID']==tic
            print(row['sequence_number'],f[1].data['FLUX'].shape,flush=True)
        Path(str(dest)+'.tmp').replace(dest)
        time.sleep(1)
if __name__=='__main__':fetch_tp(TIC)
