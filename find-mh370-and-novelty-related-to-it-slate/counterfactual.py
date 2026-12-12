"""Small deterministic replay of the counterfactual pair and perturbation checks."""
import numpy as np
import pandas as pd
from pair_fields import *
from pair_fit import shift_pair


def examples():
    rows=[]
    a=pd.read_csv(R/'pair_grid.csv')
    b=pd.read_csv(R/'translations.csv')
    c=pd.read_csv(R/'minimax.csv')
    for d in DEPTHS:
        base=a.query('step==0.5 and minimum_pct==0 and depth==@d')
        for method in ['glob','g12','same_settings']:
            rows.append((method,d,0,base[base.condition==method].iloc[0]))
        z=b.query('depth==@d')
        w=z.loc[z.best_km.idxmin()]
        rows.append(('artificial',d,int(w.translation_km),w))
        z=c[c.inside&(c['shift']==.5)&(c.depth==d)]
        rows.append(('continuous',d,0,z.loc[z.refit_km.idxmin()]))
    return rows


def perturb():
    raw,stop=targets()
    # Keep the same water motion parameters for each product.
    r=[]
    for case,dep,shift,w in examples():
        goal=shift_pair(raw,shift)
        settings=[('nominal',0,0,0,0)]
        for radius in (1,5,10):
            settings.extend([(f'{radius}km',radius,a,0,0) for a in range(0,360,15)])
        for size in (.1,.25):
            for vector in [(1,0),(0,1),(-1,0),(0,-1)]:
                settings.append((f'{size:g}pct',0,0,vector[0]*size,vector[1]*size))
        _,radius,az,dp1,dp2=zip(*settings)
        n=len(settings)
        pos=np.stack(WGS.fwd(np.full(n,w.lon),np.full(n,w.lat),np.array(az),np.array(radius)*1000)[:2],axis=1)
        f=np.c_[w.east_pct+np.array(dp1),w.west_pct+np.array(dp2)]
        left=np.array([w.east_left,w.west_left])
        e=[]
        for m in MODELS:
            z=track(pos[:,None,:],T0,stop,m,dep,f,left,hours=.5)
            e.append(distance(z,goal))
        e=np.stack(e)
        for j,(label,_,_,_,_) in enumerate(settings):
            r.append(dict(example=case,depth=dep,translation=shift,perturbation=label,trial=j,
                          lon=pos[j,0],lat=pos[j,1],east_pct=f[j,0],west_pct=f[j,1],
                          east_left=left[0],west_left=left[1],
                          glob_e=e[0,j,0],glob_w=e[0,j,1],g12_e=e[1,j,0],g12_w=e[1,j,1],
                          worst=e[:,j].max()))
    a=pd.DataFrame(r)
    a.to_csv(R/'perturbed.csv',index=False,float_format='%.7f')
    z=a.groupby(['example','depth','perturbation']).worst.agg(['min','median','max','size']).reset_index()
    z.to_csv(R/'perturbed_summary.csv',index=False,float_format='%.5f')
    print(a[a.trial==0].round(2).to_string(index=False))
    print(z[(z.example=='continuous')&(z.depth==15)].round(2).to_string(index=False))


if __name__=='__main__':
    perturb()
