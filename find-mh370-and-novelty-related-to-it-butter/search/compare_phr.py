"""Within-scene rating contrasts and sensitivity of orientation diagnostics."""
from .texture import *
from scipy.stats import rankdata
import itertools
def conditional(a,items,cut=5,n=30000):
    # AUC within scenes, visible ratings only. Preserve grade frequencies by scene.
    rng=np.random.default_rng(30957)
    obs=np.zeros(len(items));rep=np.zeros((n,len(items)))
    total=0
    for scene,v in a.groupby('scene'):
        ispos=v.grade.to_numpy()>=cut
        m=ispos.sum();q=len(v)-m
        if m==0 or q==0:continue
        rank=rankdata(v[items].to_numpy(),axis=0)
        den=m*q
        obs+=rank[ispos].sum(0)-m*(m+1)/2
        j=np.argpartition(rng.random((n,len(v))),m-1,axis=1)[:,:m]
        rep+=rank[j].sum(1)-m*(m+1)/2
        total+=den
    return [dict(item=k,cut=cut,nrep=n,pairs=total,auc=r/total,tail=(1+(abs(rep[:,i]-total/2)>=abs(r-total/2)).sum())/(1+n)) for i,(k,r)in enumerate(zip(items,obs))]
def statsdf():
    a=pd.read_csv(R/'phr_texture.csv')
    b=pd.read_csv(R/'phr_bright.csv')
    names=['light','blue','dip','ax1','ax2','alignment','proj','texture','delta_light','delta_blue','delta_dip','delta_alignment','delta_proj','delta_texture','pixels']
    for (inner,threshold),d in b.groupby(['inner','threshold']):
        name=f'bright_{inner}_{threshold}'
        a=a.merge(d[['point','scene','bright']].rename(columns={'bright':name}),on=['point','scene'],validate='1:1')
        names+=[name]
    remove=(a.scene==4)&a.point.between(2,5)
    out=[]
    for group,sub in [('all',a),('one',a[(~remove)|(a.point==2)]),('none',a[~remove])]:
        for cut in [4,5]:
            out+=[dict(group=group,**v)for v in conditional(sub,names,cut)]
    z=pd.DataFrame(out)
    z.to_csv(R/'phr_ranks.csv',index=False,float_format='%.6f')
    print(z[(z.group=='all')&(z.cut==5)].round(3).to_string(index=False))
    print(z.nsmallest(6,'tail').round(4).to_string(index=False))
def repeat(s=1.,central=.21):
    def calc(im,size):return measure(im,size,s,central)
    a=pd.read_csv(R/'phr_texture.csv')
    b=pd.read_csv(R/'phr_controls.csv')
    diagnostics=[]
    for r,(scene,p,page,j,img) in zip(a.itertuples(),panels()):
        assert (r.scene,r.point)==(scene,p)
        def compute(start):
            return calc(img[start:start+r.dy-7,r.x+4:r.u-3],(r.dx+r.dy)/2)
        obs=compute(r.y+4)
        d=pd.DataFrame([compute(start)for start in b.loc[(b.scene==scene)&(b.point==p),'y0']])
        if s==1 and central==.21:
            assert abs(obs['light']-r.light)<1.e-5
        for model,ctrl in [('bright',d.loc[d.light.idxmax()]),('median',d.median()),('adjacent',d.iloc[0])]:
            diagnostics.append(dict(scene=scene,point=p,grade=r.grade,model=model,light=obs['light'],ref=ctrl.light,coherence=obs['alignment'],control=ctrl.alignment,
                               delta=obs['alignment']-ctrl.alignment,energy=obs['proj']-ctrl.proj,screen=(obs['light']>ctrl.light)))
    t=pd.DataFrame(diagnostics)
    out=[]
    for setting,g in t.groupby('model'):
        for mode,q in [('all',g),('grade5',g[g.grade==5]),('lowest',g[g.grade<=2]),('quartet',g[(g.scene==4)&g.point.between(2,5)])]:
            out.append(dict(smoothing=s,core=central,control_type=setting,subsample=mode,n=len(q),brighter=q.screen.sum(),less_aligned=(q.delta<0).sum(),
                          mean_axis=q.coherence.mean(),mean_control=q.control.mean(),mean_delta=q.delta.mean(),delta_weighted=q.energy.mean()))
    return out
def main():
    statsdf()
    out=[]
    for s,central in [(1.,.21),(.65,.21),(1.5,.21),(1.,.14),(1.,.29)]:
        out+=repeat(s,central)
    z=pd.DataFrame(out)
    z.to_csv(R/'phr_sensitivity.csv',index=False,float_format='%.6f')
    print(z[(z.control_type=='bright')|((z.subsample=='all')&(z.smoothing==1.))].round(3).to_string(index=False))
if __name__=='__main__':main()
