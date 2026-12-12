"""Perturb the coarse bed with independent smooth vertical errors in each realization.
Use hypothetical magnitudes only. They are not calibrated error estimates.
"""
from .alternatives import *
from . import precise
from types import SimpleNamespace
def main(partial=False):
    root=D if partial else R
    table=pd.read_csv(root/'tow_texture.csv').set_index('key')
    rows=gc();bed=dem();f=precise.analytic()
    inputs=[]
    for key in SITES[:2]:
        i,j=map(int,key[1:].split('-'))
        r=SimpleNamespace(i=i,j=j,offset=pos(geo(i,j)))
        a=fit(805,r,'box')
        # One common set of 4,096 trials, not used in the other stress tests.
        z=bed[i-40:i+41,j-40:j+41].copy()

        for length in [0.,1.]:
            for rep in range(48):
                rng=np.random.default_rng(37204+rep)
                eps=gaussian_filter(rng.standard_normal(z.shape),length)
                eps=(eps-eps.mean())/eps.std()
                for height in [0,5,15,30]:
                    if height==0 and (rep>0 or length!=0):continue
                    inputs.append((key,r,z,eps,height,length,rep,a))
    def work(t):
        k,r,z,eps,h,l,rep,a=t
        d=(z+h*eps).astype('f4')
        res=outcomes(simulate(f,d,40,40,*rows[r.i,1:3],a))
        return dict(key=k,sigma=h,blur_cells=l,rep=rep,n=res[0],full=res[1],high=res[2],both=res[5],percent=100*res[1]/res[0])
    with ThreadPoolExecutor(max_workers=3)as pool:out=pd.DataFrame(list(pool.map(work,inputs)))
    out.to_csv(root/'elevation_sensitivity.csv',index=False,float_format='%.6f')
    summary=out.groupby(['key','sigma','blur_cells']).percent.agg(['min',lambda a:a.quantile(.1),'median',lambda a:a.quantile(.9),'max']).reset_index()
    summary.columns=['key','sigma','blur_cells','minimum','p10','median','p90','maximum']
    summary.to_csv(root/'elevation_summary.csv',float_format='%.6f',index=False)
    print(summary.round(2).to_string(index=False))
if __name__=='__main__':main('--partial'in sys.argv)
