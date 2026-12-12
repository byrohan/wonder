"""Fetch and unpack the public regional 150 m bathymetry for topographic context only."""
from sea import ROOT,verify
import rasterio,zipfile,subprocess,shutil
URL='https://files.ausseabed.gov.au/survey/Southern%20Indian%20Ocean%20(MH370)%20Bathymetry%202017%20150m.zip'
SHA='17b310edaf77859159947b8791bacd39e547246a5b3db2e7398d6f53b3b7480c'
def terrain():
    path=ROOT/'visibility'/'regional.zip'
    path.parent.mkdir(exist_ok=True,parents=True)
    if not path.exists():
        subprocess.run(['curl','-fsSL','--retry','2','--max-time','120','-o',str(path),URL],check=True)
    verify(path,SHA)
    with zipfile.ZipFile(path) as z:
        tif,=[f for f in z.namelist() if f.lower().endswith('.tif')]
    return rasterio.open('zip://'+str(path.resolve())+'!'+tif)
if __name__=='__main__':
    with terrain() as t: print(t.profile)
