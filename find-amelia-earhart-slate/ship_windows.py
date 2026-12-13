"""Place Olive R377 on the same chart as the eastern and alternative areas.

An assumed missed footprint is deliberately extreme. No vessel identified.
"""
import argparse,csv,hashlib,json,subprocess
from pathlib import Path
import numpy as np
from focus_report import load,pooled
from focus import FROZEN,LO,SHAPE
from sea import H,ROT
from strips import STRIPS
from shapely.geometry import Point,Polygon
from shapely.ops import unary_union

OUT=Path('sources/traffic')
URL='https://raw.githubusercontent.com/byrohan/wonder/172236eb6ec0c45c224bf94d05f42eaaf7fd6154/find-amelia-earhart-olive/out/ships.json'
SHA='6675c2df964abeb0cae1f847dcb49527e2e14a0343788682416a397d95981113'
LOC={**{k:(FROZEN[k],(10,10)) for k in ['mid','E16','E32','G2','B26']},'core':((20,28),(6,6)),
     **{k:(q,(20,5)) for k,q in STRIPS.items()},'pairEast':((18,26),(10,10)),
     'stepE':((12,56),(10,10)),'stepW':((16,-50),(10,10))}
CORNERS=np.array([[-1,-1],[-1,1],[1,1],[1,-1],[-1,-1]])


def inputs():
    OUT.mkdir(exist_ok=True,parents=True)
    path=OUT/'r377.json'
    if not path.exists():
        subprocess.run(['curl','-fsSL','--max-filesize','500000','--max-time','45',URL,'-o',str(path)],check=True)
    assert hashlib.sha256(path.read_bytes()).hexdigest()==SHA
    return json.loads(path.read_bytes())['vessels']


def write(prefix,suffix,head,rows):
    if prefix:
        with open(prefix+suffix+'.csv','w',newline='') as f:
            w=csv.writer(f);w.writerow(head.split());w.writerows(rows)


def run(prefix):
    vessels=inputs()
    ll=np.array([[q['lon']+360,q['lat']] for q in vessels])
    sb=(ll-H)*60@ROT.T
    zones={k:Polygon(p+CORNERS*w) for k,(p,w) in LOC.items()}
    dist=[]
    for z,r in zip(sb,vessels):
        d=[zones[k].distance(Point(z)) for k in LOC]
        np.testing.assert_allclose(d,[np.linalg.norm(np.maximum(0,abs(z-p)-w)) for p,w in LOC.values()],atol=1.e-10)
        dist.append([r['when'],r['lat'],r['lon'],*z,*d])
        print('distance',r['when'],np.round(d,3))
    write(prefix,'-distances','time lat lon s b '+' '.join(LOC),dist)
    data=load();ids=data[1];m=pooled(data)[3]
    ix=[j for j,k in enumerate(ids) if k.endswith('_basic') and '_carry_' not in k]
    assert len(ix)==45
    names=[ids[j] for j in ix]
    z=m[ix].reshape(len(ix),-1)
    # Cell centres. All areas follow integer grid boundaries.
    xy=np.indices(SHAPE).reshape(2,-1).T+LO+.5
    within=np.stack([(np.abs(xy-p)<w).all(1) for p,w in LOC.values()])
    np.testing.assert_equal(within.sum(1),np.array([a.area for a in zones.values()]))
    total=z@within.T
    rows=[];af=[]
    for season,pts in [('2023',sb[:2]),('2024',sb[2:]),('both',sb)]:
        d=np.linalg.norm(xy[:,None]-pts,axis=-1).min(1)
        for r in [5,10,15,20,25,30,35,40,50]:
            circles=unary_union([Point(x).buffer(r,quad_segs=512) for x in pts])
            area=np.array([a.intersection(circles).area/a.area for a in zones.values()])
            af.append([season,r,*area])
            # Bound unknown locations within 1 NM bins by the half diagonal.
            cut=np.array([r-2**-.5,r,r+2**-.5])
            rm=np.stack([z[:,d<q]@within[:,d<q].T for q in cut])
            np.testing.assert_array_less(rm[0]-1.e-10,rm[1])
            np.testing.assert_array_less(rm[1]-1.e-10,rm[2])
            assert (rm[2]<=total+1.e-9).all()
            for k,key in enumerate(LOC):
                lost=np.divide(rm[:,:,k],total[:,k],out=np.zeros_like(rm[:,:,k]),where=total[:,k]>0.)
                for j,case in enumerate(names):
                    rows.append([season,r,case,key,area[k],total[j,k],*lost[:,j],total[j,k]-rm[1,j,k]])
                if key in ['adaptive','mid','core','G2','B26','constant'] and season=='both' and r in [10,20,30,40]:
                    print('removed %',key,r,np.round(100*np.r_[area[k],lost[0].min(),np.percentile(lost[1],[0,50,100]),lost[2].max()],3))
    write(prefix,'-overlap','season radius '+' '.join(LOC),af)
    write(prefix,'','season radius case area fractionCovered before lossLow lossMid lossHigh after',rows)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out')
    run(p.parse_args().out)
