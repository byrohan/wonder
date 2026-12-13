"""Validate near-surface wind transfer using IGRA station and year holdouts."""
import argparse,csv
from profile_check import station,IDS,ROT
import numpy as np


def full(altitude=250):
    return np.concatenate([np.column_stack((np.full(len(b),i),b)) for i,s in enumerate(IDS)
                           if len(b:=station(s,altitude))])


def fit(x,y,z):
    op=np.linalg.lstsq(np.column_stack((np.ones(len(x)),x)),y,rcond=None)[0]
    return op[0]+z@op[1:]


def candidates(x,y):
    # Surface and high-level vector winds.
    s=x[:,:2];h=x[:,-2:]
    return {'high':(None,h),'surface':(None,s),'calHigh':(h,None),
        'calSurface':(s,None),'both':(x,None)}


def predict(x,y,train,test):
    out={}
    for name,(design,offset) in candidates(x,y).items():
        if design is None:out[name]=offset[test];continue
        if offset is None:offset=np.zeros_like(y)
        out[name]=offset[test]+fit(design[train],(y-offset)[train],design[test])
    return out


def held(a,hold='station'):
    x=a[:,[5,6]+list(range(9,a.shape[1]))]
    y=a[:,7:9]
    col=2 if hold=='year' else 0
    result={}
    for group in np.unique(a[:,col]):
        test=a[:,col]==group
        for name,v in predict(x,y,~test,test).items():
            if name not in result:result[name]=np.full_like(y,np.nan)
            result[name][test]=v
    assert all(np.isfinite(v).all() for v in result.values())
    return result


def evaluate(a,verbose=True):
    rows=[]
    y=a[:,7:9]
    near=np.linalg.norm(a[:,5:7]-[-7,0],axis=1)<=3.
    for hold in ['station','year']:
        res=held(a,hold)
        for filt,title in [(np.ones(len(a),bool),'all'),(near,'E7')]:
            for j,label in [(-1,'all'),*enumerate(IDS)]:
                active=filt if j<0 else filt&(a[:,0]==j)
                if active.sum()<5:continue
                line=[]
                for key,r in res.items():
                    delta=(r[active]-y[active])@ROT.T
                    rms=np.sqrt((delta**2).mean(0))
                    line.append(key+'='+str(round(float(rms[1]),2)))
                    rows.append([hold,title,label,int(active.sum()),key,*rms,*delta.mean(0),
                            *np.mean(abs(delta),0)])
                if verbose and (hold=='station' or j<0):
                    print(hold,title,label,int(active.sum()),' '.join(line))
    return rows


def blocks(a,n=4000):
    # Dependence within weather regimes. Keep an entire station-month
    # together. Condition on fits, resample the test errors only.
    pred=held(a)
    y=a[:,7:9]
    for condition,sel in [('all',np.ones(len(a),bool)),('E7',np.linalg.norm(a[:,5:7]-[-7,0],axis=1)<=3.)]:
        for model,control in [('calSurface','calHigh'),('both','calSurface')]:
            err=[]
            for label in (model,control):
                q=((pred[label][sel]-y[sel])@ROT[1])**2
                units,inv=np.unique(a[sel][:,[0,2,3]],axis=0,return_inverse=True)
                err.append(np.bincount(inv,weights=q))
            num=np.bincount(inv)
            rng=np.random.default_rng(837)
            dif=[]
            for k in range(0,n,100):
                ix=rng.integers(0,len(num),(100,len(num)))
                f=np.sqrt(np.array([e[ix].sum(1)/num[ix].sum(1) for e in err]))
                dif.extend(f[0]-f[1])
            print(condition,model,control,len(units),'blocks',np.round(np.percentile(dif,[2.5,50,97.5]),3))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--csv')
    z=p.parse_args()
    b=[]
    for cutoff in (100,250,450):
        print('height tolerance m',cutoff)
        a=full(cutoff)
        b.extend([[cutoff,*row] for row in evaluate(a)])
        blocks(a)
    if z.csv:
        with open(z.csv,'w',newline='') as f:
            w=csv.writer(f);w.writerow(['test','hold','condition','station','n','method','rms_s','rms_b',
             'bias_s','bias_b','mae_s','mae_b']);w.writerows(b)
