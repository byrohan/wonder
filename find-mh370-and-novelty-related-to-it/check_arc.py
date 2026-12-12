"""R7 check via a constrained minimum in local azimuthal equidistant metres.

Constants as in Ashton et al. Tables 2-4 and the public reference arc.
https://doi.org/10.1017/S037346331400068X
"""
from pyproj import Transformer
import numpy as np
from scipy.optimize import minimize
from geo import write_csv

PERTH=np.array([-2368.8,4881.1,-3342.0])*1000
SAT=1000*(np.array([18177.5,38051.7,440.0])*(31/600)+np.array([18178.4,38050.8,390.5])*(569/600))
GROUND=np.linalg.norm(PERTH-SAT)
SITES={6:(94.45410,-33.87390),7:(87.82790,-37.94154)}

def solve(position,feet,offset):
    lon,lat=position
    crs=f"+proj=aeqd +lat_0={lat} +lon_0={lon} +datum=WGS84 +units=m"
    transform=Transformer.from_crs(crs,"EPSG:4978",always_xy=True)
    target=(18400+offset+495679)*299792458/2e6-GROUND
    def residual(km):
        xyz=np.array(transform.transform(km[0]*1000,km[1]*1000,feet*.3048))
        return (np.linalg.norm(xyz-SAT)-target)/1000
    # The distance from local origin equals the ellipsoidal geodesic length.
    opt=minimize(lambda p: p@p,np.zeros(2),jac=lambda p:2*p,method='SLSQP',
                 constraints={"type":"eq","fun":residual},options={"ftol":1e-9,"maxiter":200,"eps":1e-4})
    if abs(residual(opt.x))>1e-6 or not opt.success:
        raise RuntimeError(str(opt))
    return float(np.sign(residual([0,0]))*np.linalg.norm(opt.x)/1.852)

if __name__=="__main__":
    rows=[]
    for key,xy in SITES.items():
        group=[dict(rank=key,feet=h,bto_offset_us=d,signed_nm=round(solve(xy,h,d),6))
               for h in [0,10000,20000,30000,40000] for d in [-50,-30,0,30,50]]
        nums=[r["signed_nm"] for r in group]
        print(key,min(nums),max(nums),"nominal",nums[-3],"within 20 NM",sum(abs(x)<=20 for x in nums))
        rows.extend(group)
    write_csv('arc_checks.csv',rows)
