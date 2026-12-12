"""Replay 17NW using a tiny attributed DEM cutout and published line offsets.
After installation, no downloads or regional caches are needed.
"""
import json,sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import qmc
from . import precise
from .fields import layouts,simulate
from .tow_plan import draw
from .terrain_grid import R,gc,dem,geo
from contacts import pos
folder=R/'example'
def extract():
    folder.mkdir(exist_ok=True)
    i,j=5448,6589
    _,dx,dy,heading=gc()[i,:4]
    lon,lat=geo(i,j)
    meta=dict(key='V5448-06589',lat=lat,lon=lon,row=i,col=j,dx=dx,dy=dy,az_rad=heading,
        ref_nw_m=pos((lon,lat)),description='Elevation in metres, increasing columns east, increasing rows south. Native grid positions relative to centre [40,40]. No-data values are nan.',
        credit="Cropped and reformatted from Geoscience Australia Phase 1 bathymetry on behalf of the governments of Australia, Malaysia and the People's Republic of China. CC BY 4.0.",
        licence='https://creativecommons.org/licenses/by/4.0/',source='https://dev.ecat.ga.gov.au/geonetwork/srv/api/records/d887e71a-71dc-4851-94a9-920f7b7cc7e5')
    (folder/'site.json').write_text(json.dumps(meta,indent=1)+'\n')
    np.savetxt(folder/'bed.csv',dem()[i-40:i+41,j-40:j+41],delimiter=',',fmt='%.10g')
def replay():
    s=json.loads((folder/'site.json').read_text())
    z=np.loadtxt(folder/'bed.csv',delimiter=',',dtype='f4')
    assert z.shape==(81,81)
    marks=pd.read_csv('results/line_contacts.csv')
    pts=marks[marks.direction=='NW'].to_dict('records')
    assert len(pts)==8
    fn=precise.analytic()
    summary={}
    for kind in ['fitted','wide','mate','interleave']:
        counts=np.zeros(4,dtype='int64')
        for rep in [986,987,988,989]:
            f=layouts('wide' if kind=='wide'else 'box',12,rep)
            u=qmc.Sobol(d=3,scramble=True,seed=112+rep).random_base2(12)
            step,intercept=draw(pts,*u[:,:2].T,150)
            f[:,0]=s['az_rad']+f[:,0]/3.
            f[:,1]=step;f[:,2]=s['ref_nw_m']-intercept+300*(u[:,2]-.5)
            if kind=='mate':
                f[:,4]=0.;f[:,3]=s['ref_nw_m']-intercept+300*(f[:,3]/1700-.5)
            elif kind=='interleave':
                f[:,4]=0.;f[:,3]=f[:,2]+step/2.
            else:f[:,3]*=step/1700.
            a=simulate(fn,z,40,40,s['dx'],s['dy'],f)
            q=a[a[:,9]==1]
            counts+=np.r_[len(q),(q[:,[0,2,8]]==32).sum(0)]
        summary[kind]=counts
        print(kind,'valid, full, high, with second grid',*counts)
    # Only now compare with the public experiment.
    table=pd.read_csv(R/'tow_stress.csv')
    for k,counts in summary.items():
        row=table[(table.key==s['key'])&(table.case==k)].iloc[0]
        np.testing.assert_array_equal(counts,row[['n','full','high','both']].astype(int).values)
    print('All 16 counts agree.')
if __name__=='__main__':
    if '--extract' in sys.argv:extract()
    replay()
