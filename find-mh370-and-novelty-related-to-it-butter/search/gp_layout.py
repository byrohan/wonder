"""Repeat the field experiment on the charted Z2 grid. Lateral displacement is common to adjacent lines."""
from .regional import choose,outcomes,layouts,simulate,K,build,D,R,dem,gc,ThreadPoolExecutor
from .gp_trials import P,BACK,GEOD,NW,DIR,ZERO,posline,z2
import numpy as np,pandas as pd,time
from scipy.stats import qmc
FOLDER=D/'zplan';FOLDER.mkdir(exist_ok=True)
def positions(t):
    a=t.copy()
    u,v=z2(a.lon.values,a.lat.values)
    j=np.rint(v/1600).astype(int)
    a['nearline']=np.where(j<=2,6-2*j,2*j-5)
    assert np.all(posline(a.nearline)==1600*j)
    a['nw6']=v;a['chain_m']=u
    # Convert grid bearing and distances to local ground quantities.
    orig=np.array(P.transform(a.lon.values,a.lat.values)).T
    def vec(x):return BACK.transform(*x.T)
    heading=GEOD.inv(*vec(orig-500*DIR),*vec(orig+500*DIR))[0]
    step=GEOD.inv(*vec(orig-800*NW),*vec(orig+800*NW))[2]
    a['heading_deg']=heading;a['spacing_m']=step
    a['cross_m']=(v-1600*j)*step/1600
    a['pair1']=np.where(a.cross_m>0,j,j-1)
    a['pair2']=a.pair1+1
    for k in [1,2]:
        i=a['pair'+str(k)]
        a['z'+str(k)]=np.where(i<=2,6-2*i,2*i-5)
    # Outside this boundary the adjacent line number has not been established by these data.
    a['bounded']=(np.maximum(a.z1,a.z2)<=28)&(np.minimum(a.z1,a.z2)>=1)&(np.maximum(a.z1%2*a.z1,a.z2%2*a.z2)<=23)
    return a
SCENARIOS=['phase','plan','s150','s300','long']
BATCH=48
def base(m=11,rep=76):
    box=layouts('box',m,rep=rep)
    wide=layouts('wide',m,rep=rep)
    return [(key,wide if key=='long'else box)for key in SCENARIOS]
def design(row,key,a):
    f=a.copy()
    phase=a[:,2]/1700
    f[:,0]*=0 if key=='plan' else 2/15
    f[:,0]+=np.deg2rad(row.heading_deg)
    f[:,1]=row.spacing_m
    f[:,2]=row.cross_m+(phase-.5)*dict(phase=row.spacing_m,plan=0,s150=300,s300=600,long=300)[key]
    f[:,3]*=row.spacing_m/1700
    return f
def one(fn,z,rows,bases,row,step=1.):
    i,j=row.row,row.col
    _,dx,dy=rows[i,:3]
    return np.concatenate([outcomes(simulate(fn,z,i,j,dx,dy,design(row,key,a),step=step))for key,a in bases])
def columns():
    return [k+'_'+s for k in SCENARIOS for s in ('n full full_high full_env full_cross full_both most most_high most_env most_cross most_both sum sum_env sum_both').split()]
def main(nt=2):
    t=choose()
    t=positions(t[t.layer==2].reset_index(drop=True))
    print('sites',len(t),'inside',t.bounded.sum(),flush=True)
    fn=build('gp_survey.so');z=dem();rows=gc();cases=base()
    start=time.time();acc=[]
    with ThreadPoolExecutor(max_workers=nt) as pool:
        for a in range(0,len(t),BATCH):
            dest=FOLDER/f'run{a:06d}.npz'
            p=t.iloc[a:a+BATCH]
            if dest.exists():
                with np.load(dest)as f:
                    np.testing.assert_array_equal(f['ij'],p[['row','col']].values)
                    b=f['v']
            else:
                b=np.array(list(pool.map(lambda r:one(fn,z,rows,cases,r),p.itertuples())))
                with dest.with_suffix('.part').open('wb')as h:np.savez_compressed(h,ij=p[['row','col']].values,v=b)
                dest.with_suffix('.part').replace(dest)
            acc.append(b)
            if a%(BATCH*8)==0:print('done',a+len(b),'wall',round(time.time()-start),'cpu',round(time.process_time()),'peaks',b[:,1::14].max(axis=0),flush=True)
    pd.concat([t,pd.DataFrame(np.vstack(acc),columns=columns())],axis=1).to_csv(D/'gp_reg.csv',index=False,float_format='%.8f')
    print('finished',len(t),'wall',round(time.time()-start),'cpu',round(time.process_time()),flush=True)
if __name__=='__main__':main()
