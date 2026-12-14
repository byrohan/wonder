"""Refit the Kepler lead with independent local linear baselines.

The trapezoid is a shape diagnostic, not a full stellar limb-darkening model.
"""
from vet import *
from scipy.optimize import least_squares
from scipy.stats import chi2
from urllib.parse import urlencode

SEEDS={9718066:(1,271354634),6021193:(0,258349590),8280511:(4,164414655),10130039:(0,158394479),10657406:(0,158785055)}

def lead(k):
    return predictions(k,SEEDS[k][0],'spectral' if k==10657406 else 'blind')

def gaia(k):
    r=groups()[k]['koi'][0]
    path=D/f'gaia{k}.json'
    if not path.exists():
        req={'service':'Mast.Catalogs.GaiaDR3.Cone','params':{'ra':float(r['ra']),'dec':float(r['dec']),'radius':.007},'format':'json','pagesize':100,'page':1}
        path.write_bytes(get('https://mast.stsci.edu/api/v0/invoke?'+urlencode({'request':json.dumps(req)})))
    stars=sorted(json.loads(path.read_text())['data'],key=lambda x:x['phot_g_mean_mag'] or 100.)
    result=[]
    for x in stars:
        dx=(x['ra']-float(r['ra']))*3600*np.cos(np.deg2rad(x['dec']))-.005*(x['pmra'] or 0)
        dy=(x['dec']-float(r['dec']))*3600-.005*(x['pmdec'] or 0)
        result.append(dict(id=x['source_id'],g=x['phot_g_mean_mag'],east=dx,north=dy,ruwe=x['ruwe']))
    return result

def shape(dt,d,cad=CAD):
    # Fixed 10% ingress, area d, convolved with one long cadence.
    x=np.abs(dt[:,None]+np.linspace(-.45,.45,10)*cad)
    return np.clip((.55*d-x)/(.1*d),0,1).mean(axis=1)

def segments(k,r,field='pdc',outer=3.,strict=False,skip=0,scale=1):
    p,e,d=[r[j] for j in ['period','epoch','duration']]
    t,y,q=inputs(k,field,skip,scale=scale,strict=strict)
    n=np.rint((t-e)/p).astype(int)
    x=t-(e+p*n)
    sel=abs(x)<d*outer
    out=[]
    for cycle in np.unique(n[sel]):
        ix=np.flatnonzero(sel&(n==cycle))
        if len(np.unique(q[ix]))!=1:continue
        u=x[ix]/d;v=y[ix]
        if min((u<-.82).sum(),(u>.82).sum())<4 or (abs(u)<.5).sum()<d*.45/CAD:continue
        ref=abs(u)>.82
        for _ in range(3):
            model=np.polyval(np.polyfit(u[ref],v[ref],1),u)
            z=v-model;s=max(1.,mad(z[ref]))
            ref=(abs(u)>.82)&(abs(z)<5*s)
        use=(abs(z)<6*s)|(abs(u)<.8)
        if min((u[use]<-.82).sum(),(u[use]>.82).sum())<3:continue
        out.append((t[ix][use],v[use],s,cycle,int(q[ix[0]])))
    return out

def fit(k,r,field='pdc',outer=3.,strict=False,skip=0,scale=1):
    seg=segments(k,r,field,outer,strict,skip,scale)
    if len(seg)<5:raise ValueError('too few segments')
    t,y=np.concatenate([s[0] for s in seg]),np.concatenate([s[1] for s in seg])
    sc=np.array([s[2] for s in seg])
    group=np.repeat(np.arange(len(seg)),[len(s[0]) for s in seg])
    num=np.array([s[3] for s in seg])[group]
    err=np.maximum(sc,.7*np.median(sc))[group]
    p,e,d=[r[j] for j in ['period','epoch','duration']]
    dt=t-e-p*num
    def sumg(v):return np.bincount(group,weights=v)
    n=sumg(np.ones_like(t))
    z=dt-(sumg(dt)/n)[group]
    den=sumg(z*z)
    def project(x):return x-(sumg(x)/n)[group]-z*(sumg(x*z)/den)[group]
    y0=project(y)
    def calc(params):
        delta,shift,dur,depth=params
        return shape(dt-shift-delta*num,dur)*depth
    def residual(params):return (y0+project(calc(params)))/err
    bounds=d*p/1460
    result=least_squares(residual,[0,0,d,r['full'][0]],bounds=([-bounds,-d*.45,d*.4,-1000.],[bounds,d*.45,d*1.55,2000.]),x_scale='jac')
    delta,shift,dur,depth=result.x
    # Cluster-sandwich covariance, conservatively floored in marginal errors.
    j=result.jac
    inv=np.linalg.pinv(j.T@j)
    scores=np.array([sumg(col*result.fun) for col in j.T])
    cov=inv@scores@scores.T@inv*len(seg)/(len(seg)-1)
    se=np.maximum(np.sqrt(np.diag(cov)),np.sqrt(np.diag(inv)*np.mean(result.fun**2)))
    model=calc(result.x)
    corrected=project(y+model)-model
    diff=dt-shift-delta*num
    events=[]
    template=project(shape(diff,dur))
    dep=-sumg(y0*template)/np.maximum(sumg(template**2),1e-9)
    for i,s in enumerate(seg):
        if np.sum(template[group==i]**2)<1.e-8:continue
        events.append([s[3],s[4],e+shift+(p+delta)*s[3],dep[i],err[group==i][0]/np.sqrt(np.sum(template[group==i]**2))])
    info=dict(period=p+delta,epoch=e+shift,duration=dur,depth=depth,se=se.tolist(),
              covariance=cov.tolist(),n=len(events),nominal_dchi2=float(np.sum((y0/err)**2)-np.sum(result.fun**2)))
    return info,np.array(events),np.column_stack([diff,corrected,err,num,model])

def physics(k,info):
    r,m,temp=host(k)
    au=(m*(info['period']/365.25)**2)**(1/3)
    radius=r*109.08*np.sqrt(max(0,info['depth'])*1e-6)
    return dict(rstar=r,mstar=m,teff=temp,r_earth=radius,a_au=au,teq_K=temp*np.sqrt(.00465047*r/(2*au)),
                central_h=24*info['period']/np.pi*np.arcsin(.00465047*r/au))

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('ids',nargs='*',type=int)
    for k in ap.parse_args().ids or SEEDS:
        trial=lead(k)
        for field,outer,strict in [('pdc',3.,False),('pdc',2.,True),('sap',2.,True),('sap',3.,False),('pdc',4.,False)]:
            if trial['duration']<.05 and outer==2.:outer=4.5
            fitinfo,events,data=fit(k,trial,field,outer,strict)
            print(k,field,outer,strict,fitinfo['n'],*[round(float(fitinfo[x]),7) for x in ['period','epoch','duration','depth']],np.round(fitinfo['se'],6),int((events[:,3]>0).sum()))
            if field=='pdc' and outer==3.:
                (D/f'fit{k}.json').write_text(json.dumps(fitinfo,indent=2))
                print(json.dumps(physics(k,fitinfo)))
        print(json.dumps(gaia(k)[:3]))
