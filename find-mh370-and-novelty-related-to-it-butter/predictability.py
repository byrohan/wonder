"""Synthetic holdout. Is late SST informative about birth site or arc sector?"""
from quantify import *
from scipy.spatial.distance import cdist
from scipy.spatial import cKDTree
def sample(name,split):
    meta,z=readnear(file(name),200)
    # Common split before combining models to avoid sharing launches and noise across sets.
    choose=(z['id']%2==split)
    days,values,daily=target()
    return dict(id=z['id'][choose],t=z['T'][choose,39:][:,days],b=z['b'][choose].astype(int)//6,
                late=z['p'][choose].astype(float),sector=(z['b'][choose]*.5+28.25).astype(float))
def evaluate(test,train,g,noise,model,fold,ks=(20,80,320)):
    # Compare one trajectory to the k nearest in SST space. The error scenarios
    # are illustrative, not a validated shell error distribution.
    x=test['t']
    y=train['t']
    if noise:
        x=x+g.normal(size=x.shape)*noise+g.normal(size=(len(x),1))*noise
    base=np.eye(4)[train['b']].mean(axis=0)
    base_lat=train['sector'].mean()
    base_xy=train['late'].mean(axis=0)
    def errxy(a,b):
        u,v=np.broadcast_arrays(a,b)
        return G.inv(*u.T,*v.T)[2]/1000
    i=np.eye(4)[test['b']]
    truth=test['sector']
    brier0=((i-base)**2).sum(axis=1).mean()
    arc0=np.mean((truth-base_lat)**2)**.5
    xy0=np.median(errxy(test['late'],base_xy))
    buf={k:[] for k in ks}
    for start in range(0,len(x),128):
        sl=slice(start,start+128)
        d=cdist(x[sl],y,'sqeuclidean')
        j=np.argpartition(d,max(ks),axis=1)[:,:max(ks)]
        order=np.argsort(np.take_along_axis(d,j,axis=1),axis=1)
        j=np.take_along_axis(j,order,axis=1)
        for k in ks:
            index=j[:,:k]
            assert np.all(train['id'][index]!=test['id'][sl,None])
            predicted=np.eye(4)[train['b'][index]].mean(axis=1)
            arc=train['sector'][index].mean(axis=1)
            late=train['late'][index].mean(axis=1)
            buf[k].append(np.c_[((i[sl]-predicted)**2).sum(axis=1),(arc-truth[sl])**2,errxy(test['late'][sl],late)])
    for k in ks:
        br,ar,km=np.concatenate(buf[k]).T
        yield dict(test=model,fold=fold,noise=noise,k=k,n_train=len(y),n_test=len(x),brier0=brier0,brier=br.mean(),
                   skill=1-br.mean()/brier0,rmse0=arc0,rmse=np.sqrt(ar.mean()),median_km0=xy0,median_km=np.median(km))
def stress():
    rows=[]
    g=np.random.default_rng(812123)
    for fold in [0,1]:
        parts=[sample(name,fold) for name in ['nominal','left10','left20']]
        pool={key:np.concatenate([p[key] for p in parts]) for key in parts[0]}
        for name in ['nominal','left10','left20','surface10','surface20','left00','downwind','water','highnoise','lownoise','left15slow']:
            test=sample(name,1-fold)
            for noise in [0,.5]:
                rows.extend(evaluate(test,pool,g,noise,name,fold))
            print(name,fold,len(test['id']),flush=True)
    table=pd.DataFrame(rows).round(6)
    export('holdout',table.to_dict('records'))
    print(table.query('k==80 and noise==0').groupby('test')[['skill','rmse0','rmse','median_km0','median_km']].mean().round(4).to_string())
if __name__=='__main__':stress()
