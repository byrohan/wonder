"""Fresh mock fields for three southern archive lookups. Include contrary explanations."""
from . import tow_plan as tp,precise
from .terrain_grid import D,R,geo,gc,dem
from .fields import layouts,simulate
from .regional import outcomes
from scipy.ndimage import gaussian_filter
from scipy.stats import qmc
from lines import points
from contacts import pos
from concurrent.futures import ThreadPoolExecutor
import numpy as np,pandas as pd,sys,time
SITES=['V5448-06589','V5109-06856','V5805-05910']
def fit(rep,r,case):
    f=layouts(case if case in ['wide','tall','mix','move']else 'box',12,rep)
    u=qmc.Sobol(d=3,scramble=True,seed=112+rep).random_base2(12)
    pts=points(1)
    if case.startswith('skip'):pts=[p for p in pts if p['id']!=int(case[4:])]
    step,b=tp.draw(pts,*u[:,:2].T,150)
    fields=step
    dx=r.offset-b+300*(u[:,2]-.5)
    theta=gc()[int(r.i),3]
    f[:,0]*=(1 if case=='turn'else 1/3)
    f[:,0]+=theta
    if case in ['texture','hidden','opposite','second','pin','wide_texture']:
        if case=='wide_texture':
            case='texture';p=layouts('wide',12,rep)
            f[:,5:]=p[:,5:]
        centre={'texture':r.texture,'hidden':r.hidden,'opposite':-r.se50,'second':r.second,'pin':r.se50}[case]
        dx=centre+300*(u[:,2]-.5)
    if case=='half':dx=dx+.5*step
    if case=='mate':
        # Across the same swath a second time, with an independent local shift.
        f[:,4]=0.
        f[:,3]=r.offset-b+300*(f[:,3]/1700-.5)
    elif case=='interleave':
        f[:,4]=0.;f[:,3]=dx+.5*step
    else:f[:,3]*=step/1700.
    f[:,1]=fields;f[:,2]=dx
    return f
def main(partial=False,nt=3):
    root=D if partial else R
    t=pd.read_csv(root/'tow_texture.csv').set_index('key')
    tb=pd.read_csv(root/'tow_plan.csv')
    bed=dem();rows=gc();fn=precise.analytic()
    tasks=[]
    for key in SITES:
        i,j=map(int,key[1:].split('-'))
        a=t.loc[key].copy()
        a['i']=i;a['j']=j
        a['se50']=a.plan
        a['offset']=pos(geo(i,j))
        for case in ['fitted','wide','mix','tall','turn','move','blur','texture','hidden','second','opposite','wide_texture','mate','interleave']+['skip'+str(r['id'])for r in points(1)]:
            tasks.append((key,a,case))
    def one(task):
        key,r,case=task
        i,j=int(r.i),int(r.j)
        z=bed[i-40:i+41,j-40:j+41].copy()
        if case=='blur':
            mask=np.isfinite(z);z=gaussian_filter(np.where(mask,z,0.),.7)/np.maximum(.0001,gaussian_filter(mask.astype('f'),.7));z[~mask]=np.nan
        dx,dy=rows[i,1:3]
        out=[]
        for rep in [986,987,988,989]:
            res=outcomes(simulate(fn,z,40,40,dx,dy,fit(rep,r,case)))
            out.append(dict(key=key,case=case,rep=rep,**dict(zip('n full high raised cross both most'.split(),res))))
        return out
    x=[]
    with ThreadPoolExecutor(max_workers=nt) as p:
        for j,y in enumerate(p.map(one,tasks)):
            x+=y
            if j%10==0:print('completed',j+1,flush=True)
    a=pd.DataFrame(x);a.to_csv(root/'tow_stress_reps.csv',index=False)
    z=a.drop(columns='rep').groupby(['key','case']).sum().reset_index()
    for k in ['full','high','raised','both','most']:z[k+'_pct']=z[k]*100/z.n
    z.to_csv(root/'tow_stress.csv',index=False,float_format='%.6f')
    print(z.pivot(index='case',columns='key',values='full_pct').round(3).to_string())
    print(z[z.case.isin(['mate','interleave','fitted','wide'])][['key','case','n','both','both_pct']].round(4).to_string(index=False))
if __name__=='__main__':main('--partial'in sys.argv)
