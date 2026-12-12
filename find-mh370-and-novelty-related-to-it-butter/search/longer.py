"""Vary assumed reach and spacing. Only the nominal and 200 m variants are read here."""
from .alternatives import *
from .tow_plan import draw
from . import tow_texture
def main(partial=False):
    root=D if partial else R
    t=pd.read_csv(root/'tow_texture.csv').set_index('key')
    bed=dem();rows=gc()
    functions={d:precise.analytic(d)for d in [1000,1110,1200,1250,1300]}
    tasks=[]
    for key in SITES:
        i,j=map(int,key[1:].split('-'))
        a=t.loc[key].copy()
        a['i']=i;a['j']=j;a['se50']=a.plan;a['offset']=pos(geo(i,j))
        for reach in functions:
            for mode in ['box','wide']:
                for spacing in ['fitted','1700']:
                    tasks.append((key,a,mode,reach,spacing))
    def one(task):
        key,r,mode,reach,spacing=task
        i,j=int(r.i),int(r.j)
        z=bed[i-40:i+41,j-40:j+41].copy()
        dx,dy=rows[i,1:3]
        out=[]
        for rep in [986,987,988,989]:
            f=fit(rep,r,mode)
            if spacing=='1700':
                v=qmc.Sobol(d=3,scramble=True,seed=112+rep).random_base2(12)
                p=points(1)
                lo=max(q['offset']-q['distance']-150-1700*q['number'] for q in p)
                hi=min(q['offset']+q['distance']+150-1700*q['number'] for q in p)
                assert lo<hi
                f[:,3]*=1700/f[:,1];f[:,1]=1700
                f[:,2]=r.offset-lo-(hi-lo)*v[:,1]+300*(v[:,2]-.5)
            res=outcomes(simulate(functions[reach],z,40,40,dx,dy,f))
            out.append(res)
        n,full,high=np.sum(out,axis=0)[:3]
        return dict(key=key,mode=mode,reach=reach,spacing=spacing,n=n,full=full,high=high,full_pct=100*full/n,high_pct=100*high/n)
    with ThreadPoolExecutor(max_workers=3) as p:data=list(p.map(one,tasks))
    x=pd.DataFrame(data)
    a=pd.read_csv(root/'tow_stress.csv')
    for key in SITES:
        for mode in ['box','wide']:
            q=x[(x.key==key)&(x['mode']==mode)&(x.spacing=='fitted')].sort_values('reach')
            assert np.all(np.diff(q.full)<=0)
            assert q.full.iloc[0]==a[(a.key==key)&(a.case==('wide'if mode=='wide'else 'fitted'))].full.iloc[0]
    print(x.pivot(index=['mode','reach','spacing'],columns='key',values='full_pct').round(3).to_string())
    x.to_csv(root/'tow_reach.csv',index=False,float_format='%.7f')
if __name__=='__main__':main('--partial'in sys.argv)
