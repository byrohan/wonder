"""Bring Olive R373/R376's seabed experiment to the banked-turn flights.

Rebuild their native grid first and compare all seven published values.
Integrate the rotated domain intersections. Within each native cell assume
a uniform density. Detection fractions are hypothetical throughout.
"""
import json, hashlib, subprocess
from pathlib import Path
import numpy as np
import shapely as sh
import scipy.sparse as sparse
from pyproj import Transformer
from olive_core import X_EDGES,Y_EDGES,HOWLAND
from ranking import Chart
from orbits import ROT,LO,SHAPE
from holdout import OUT,KEYS
from coverage import run
from skyreport import peak,sweep
from reports import sweep as single
import argparse,csv

BASE='https://raw.githubusercontent.com/byrohan/wonder/b34ea2fe212b9bc41251ae252e9f777474be358e/find-amelia-earhart-olive/out/'
ROOT=Path('sources/rough')
SETTINGS=[('whole',20,1),('whole',20,3),('whole',20,.3),('whole',10,1),('whole',50,1),
          ('centre section',20,1),('centre section',10,1)]
MODE=['main','lenient','strict','weak','bright','centre','fragment']
BOX={'east':(16,24),'southwest':(-48,-26),'northwest':(72,-28),
     'G':(88,-12),'K':(52,-14),'inshore':(2,-14),'rock':(-15,-15)}


def fetch():
    ROOT.mkdir(exist_ok=True,parents=True)
    for line in Path('terrain.sha256').read_text().splitlines():
        sig,name=line.split()
        target=ROOT/name
        if not target.exists():
            tmp=target.with_suffix('.part')
            subprocess.run(['curl','-fsSL','--proto','=https','--proto-redir','=https',
                 '--max-filesize','32000000','--max-time','120','-o',str(tmp),BASE+name],check=True)
            assert hashlib.sha256(tmp.read_bytes()).hexdigest()==sig
            tmp.replace(target)
        assert hashlib.sha256(target.read_bytes()).hexdigest()==sig


def layers():
    fetch()
    control=json.loads((ROOT/'where_final.json').read_text())
    trials=json.loads((ROOT/'waitt_plant.json').read_text())
    fam=sorted([d for d in trials.values() if isinstance(d,dict) and 'mean_roughness' in d],
               key=lambda d:d['mean_roughness'])
    xaxis=[d['mean_roughness'] for d in fam]
    with np.load(ROOT/'waitt_hide.npz') as f:
        lon,lat=Transformer.from_crs(32601,4326,always_xy=True).transform(f['east_m'],f['north_m'])
        x=((lon+180)%360-180-HOWLAND[1])*60*np.cos(np.radians(HOWLAND[0]))
        y=(lat-HOWLAND[0])*60
        rough=f['roughness']
    with np.load(ROOT/'waitt_lines.npz') as f:
        covered,usable,unknown=[f[k].astype(float) for k in ['data','good','none']]
    with np.load(ROOT/'where_pooled.npz') as f:
        prior=f['prior'].astype(float)
        prior/=prior.sum()
        assert np.array_equal(f['x_edges_nm'],X_EDGES) and np.array_equal(f['y_edges_nm'],Y_EDGES)
    chart=Chart().cover
    assert chart.shape==prior.shape
    extra=np.maximum(chart-covered,0.)
    poor=np.maximum(covered-usable-unknown,0.)
    def hist(w):return np.histogram2d(y,x,bins=(Y_EDGES,X_EDGES),weights=w)[0]
    count=hist(None)
    data={}
    # Mirror where_final.py curve and layer, no outside scripts executed.
    for i,(name,(section,level,rate)) in enumerate(zip(MODE,SETTINGS)):
        key=f'{section}, {level} times the sediment floor, bright and shadow'
        measure=f'found at {rate} false alarms per sq km'
        recovery=np.array([d[key][measure] for d in fam])
        rel=(recovery/recovery[0]).clip(0,1)
        gain=hist(.95*np.interp(rough,xaxis,rel))
        p=np.divide(gain,count,out=np.full_like(gain,.95),where=count>0)
        real=usable*p+.4*poor+.8*unknown
        pd=(real+.9*extra).clip(0,1)
        post=prior*(1.-pd)
        half=4*(1+int(np.searchsorted(np.sort(post.ravel())[::-1].cumsum(),.5*post.sum())))
        check=control['central'] if i==0 else list(control['cases'].values())[i-1]
        found=(prior*pd).sum()
        print('verify',name,round(found,6),half)
        assert abs(found-check['chance_sonar_would_have_found_it'])<.000501
        assert half==check['sq_nm_holding_half']
        data[name]=pd
        if not i:hold=real
    for value in (0,10,20,30,40,50,60,70,80,90,100):
        data['rest'+str(value)]=(hold+extra*(value/100)).clip(0.,1.)
    np.testing.assert_allclose(data['rest90'],data['main'])
    data['uniform']=.9*chart
    data['noSurvey']=np.zeros_like(chart)
    return prior,data


def transfer(step):
    # T @ a native density gives the *average* density on each rotated
    # cell. Areas in NM^2, no renormalization at the edge of either grid.
    path=ROOT/f'overlap-{step}.npz'
    if path.exists():return sparse.load_npz(path)
    ss,bb=np.indices(tuple(np.array(SHAPE)*2//step))
    centre=(LO+(np.stack([ss,bb],axis=-1).reshape(-1,2)+.5)*step)@ROT
    corners=centre[:,None,:]+(step/2)*np.array([[-1.,1.],[1.,1.],[1.,-1.],[-1.,-1.]])@ROT
    poly=sh.polygons(corners)
    x,y=np.meshgrid(X_EDGES[:-1],Y_EDGES[:-1])
    grid=sh.box(x.ravel(),y.ravel(),x.ravel()+2,y.ravel()+2)
    a,b=sh.STRtree(grid).query(poly)
    area=[]
    for j in range(0,len(a),30000):
        sub=slice(j,j+30000)
        area.append(sh.area(sh.intersection(poly[a[sub]],grid[b[sub]])))
    m=sparse.coo_matrix((np.concatenate(area)/step**2,(a,b)),(len(poly),len(grid))).tocsr()
    row=m@np.ones(m.shape[1])
    assert row.max()<1+1.e-10 and m.sum(0).max()*step**2<4+1.e-9
    np.testing.assert_allclose(row[np.max(abs(centre),axis=1)<170],1.,atol=1.e-11)
    sparse.save_npz(path,m)
    return m


def source(step):
    if step==2:
        from allocation import read
        from altitude import MODES
        m=read(12,6)/2+read(18,6)/2
        return {key:m[:,MODES.index(value),1] for key,value in [('carry','old'),('surface','paired')]}
    out={}
    for k,pre in [('carry',''),('surface','measured_')]:
        with np.load(OUT/(pre+'credit_20000_12_12_100_0.5.npz')) as f:
            assert f['models'].tolist()==KEYS
            out[k]=f['parts'].sum(1)
    return out


def integrate(step,only=False):
    prior,l=layers()
    t=transfer(step)
    size=tuple(np.array(SHAPE)*2//step)
    if only:return
    family=source(step)
    print('native mass bounds',[(k,np.round(v.sum((1,2)).min(),5)) for k,v in family.items()])
    for layer,surveys in l.items():
        rate=(t@surveys.ravel()).reshape(size)
        a=prior*(1.-surveys)
        post=(t@a.ravel()).reshape(1,*size)*step**2/(4*a.sum())
        yield layer,'Olive',post,np.array([1-a.sum()])
        for k,m in family.items():
            found=(m*rate).sum((1,2))
            # Preserve all weight beyond the output domain as uncovered.
            yield layer,k,m*(1-rate)/(1-found[:,None,None]),found


def rows(layer,label,m,det,step):
    fields=['support','family','fix','s','b','best','grid','detected',*BOX]
    result=[]
    for name,image,rate in zip(['pooled'] if label=='Olive' else KEYS,m,det):
        if step==2:
            a=sweep(image[None])[0]
            pt,best=peak(a)
        else:pt,best,a=single(image,10)
        values=[]
        for pos in BOX.values():
            i,j=(np.array(pos)-LO-10)//step
            if not np.any((np.array(pos)-LO-10)%step):
                values.append(a[i,j])
            else:values.append(None)
        result.append([layer,label,name,*pt,best,image.sum(),rate,*values])
    if layer in ('main','fragment','rest0','rest30','rest60','uniform','noSurvey'):
        u=np.array([r[3:14] for r in result])
        print(layer,label,'centres',np.unique(u[:,:2].astype(int),axis=0).tolist(),
             'mean best grid found ESNGK %',(100*u[:,2:10].mean(0)).round(3),flush=True)
    return fields,result


def main(step,path,only,noplan):
    fields=[];results=[];all_maps=[];names=[]
    groups={'central':[],'plant':[],'with50':[],'range':[],'unverified':[]}
    for l,k,m,d in integrate(step,only):
        fields,r=rows(l,k,m,d,step)
        results+=r
        if noplan or step!=2:continue
        for j,row in enumerate(r):
            use=[]
            if l=='main':use.append('central')
            if l in MODE:use.append('plant')
            if l in ('main','rest50'):use.append('with50')
            if l in ('main','rest0','rest30','rest60'):use.append('range')
            if l in ('main','rest0','noSurvey'):use.append('unverified')
            if not use:continue
            for g in use:groups[g].append(len(names))
            names.append('_'.join(row[:3]))
            all_maps.append(m[j])
    if path and results:
        with open(path,'w',newline='') as f:
            w=csv.writer(f);w.writerow(fields);w.writerows(results)
    if all_maps:
        a=sweep(np.stack(all_maps))
        for key in groups:
            for count in [1,2,3]:run(names,groups,a,key,20,count)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--step',type=int,choices=[1,2],default=2)
    p.add_argument('--check',action='store_true')
    p.add_argument('--skip-plan',action='store_true')
    p.add_argument('--csv')
    z=p.parse_args()
    main(z.step,z.csv,z.check,z.skip_plan)
