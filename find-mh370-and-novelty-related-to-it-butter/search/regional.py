"""Expanded layout test near both reference arcs. Fixed design and cache by batch."""
from .fields import *
from scipy.ndimage import gaussian_filter
from concurrent.futures import ThreadPoolExecutor
BATCH=64
FOLDER=D/'regional';FOLDER.mkdir(exist_ok=True)
def choose():
    p=pd.read_csv(D/'seed_table.csv')
    z=p[(p.ga_est.abs()<25)&(p.ref_est.abs()<25)].copy()
    z['group']=np.where(z.robust>=.01,'study','control')
    # Include systematic background controls sampled from remaining seeds with low score.
    a=z[z.group=='study'];b=z[z.group=='control'].sample(2000,random_state=370)
    z=pd.concat((a,b)).sample(frac=1,random_state=9370)
    return z.reset_index(drop=True)
def outcomes(v):
    q=v[v[:,9]==1,:9]
    if not len(q):return np.zeros(14,int)
    return np.r_[len(q),np.sum(q[:,[0,2,3,7,8]]==32,axis=0),np.sum(q[:,[0,2,3,7,8]]>=26,axis=0),q[:,[0,3,8]].sum(0)]
def recalc(fn,z,rows,baselist,r):
    i,j=r.row,r.col
    _,dx,dy,theta=rows[i,:4]
    a=z[i-40:i+41,j-40:j+41].copy()
    # Smoothing tests the effect of lost vertical relief, not unresolved fine topography.
    valid=np.isfinite(a)
    b=gaussian_filter(np.where(valid,a,0.),.70)/np.maximum(.0001,gaussian_filter(valid.astype('f'),.70))
    b[~valid]=np.nan
    summary=[]
    for name,f in baselist:
        # Vary spacing from 1600-1800. Hold fixed within one field.
        tmp=f.copy();tmp[:,0]+=theta
        mat=b if name=='blur' else a
        v=simulate(fn,mat,40,40,dx,dy,tmp,step=1.)
        summary.append(outcomes(v))
    return np.concatenate(summary)
def config(m=12):
    setups=[]
    for case in ('box','wide','blur'):
        f=layouts('box' if case=='blur' else case,m,rep=19)
        u=qmc.Sobol(d=7+K*2,scramble=True,seed=7324+19).random_base2(m)
        f[:,1]=1600+u[:,6]*200
        f[:,2:4]*=f[:,1,None]/1700.
        setups.append((case,f))
    return setups
def names():
    return [t+'_'+col for t in ['box','wide','blur']for col in ('n full full_high full_env full_cross full_both most most_high most_env most_cross most_both sum sum_env sum_both').split()]
def main(nthreads=3):
    fn=build();z=dem();rows=gc();table=choose()
    base=config()
    print('N',len(table),table.groupby('group').size(),flush=True)
    t=time.time()
    outputs=[]
    with ThreadPoolExecutor(max_workers=nthreads) as pool:
        for start in range(0,len(table),BATCH):
            block=table.iloc[start:start+BATCH]
            name=FOLDER/f'units{start:06d}.npz'
            if not name.exists():
                data=np.array(list(pool.map(lambda e:recalc(fn,z,rows,base,e),block.itertuples())))
                with name.with_suffix('.part').open('wb')as f:np.savez_compressed(f,v=data,idx=block[['row','col']].values)
                name.with_suffix('.part').replace(name)
            else:
                saved=np.load(name)
                np.testing.assert_array_equal(block[['row','col']].values,saved['idx'])
                data=saved['v']
            outputs.append(data)
            if start%(BATCH*8)==0:
                print(start+len(data),'elapsed',round(time.time()-t,1),'cpu',round(time.process_time(),1),'box,wide,blur maxima',data[:,[1,15,29]].max(axis=0),flush=True)
    df=pd.concat((table,pd.DataFrame(np.vstack(outputs),columns=names())),axis=1)
    df.to_csv(D/'regional.csv',index=False,float_format='%.7f')
    print('finished',len(df),'elapsed',round(time.time()-t,1),'cpu',round(time.process_time(),1))
if __name__=='__main__':main()
