"""Independent continuous interpolation check and fresh fields at selected coordinates."""
from .fields import *
from . import gp_layout as gp,regional
from scipy.ndimage import gaussian_filter
from types import SimpleNamespace
CUT=D/'precise';CUT.mkdir(exist_ok=True)
def analytic(reach=1000):
    src=Path('search/fields.cpp').read_text()
    txt=src[:src.index('    double need=')]+'''    double need=clearance(bed,x,y,at,d*ux,d*uy);
    if(!std::isfinite(need))return -1;
'''+src[src.index('    need+=at-base;'):]
    txt=txt.replace('static int los(',Path('search/cells.inc').read_text()+'\nstatic int los(')
    assert 900<=reach<=1300
    txt=txt.replace('if(std::abs(d)>1000.)','if(std::abs(d)>'+str(int(reach))+'.)')
    p=CUT/f'exact{reach}.cpp';p.write_text(txt)
    lib=CUT/f'exact{reach}.so'
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC',str(p),'-o',str(lib)],check=True)
    f=ct.CDLL(str(lib.resolve())).trials
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_double,ct.c_double,ct.c_void_p,ct.c_int,ct.c_int,ct.c_double,ct.c_void_p]
    f.restype=None
    return f
def check():
    f=analytic();g=build('tested.so');z=dem();rows=gc()
    points={q[0]:q for q in cases()}
    u=layouts('wide',m=9,rep=99)
    out=[]
    for name in ['H003','H004','H005','H008','H010','H024','S','L3-5']:
        a=runone(f,z,rows,points[name],u)
        for h in [5,1,.25]:
            b=runone(g,z,rows,points[name],u,h)
            ok=(a[:,9]==1)&(b[:,9]==1)
            assert np.all(a[ok,:9]>=b[ok,:9])
            out.append(dict(key=name,step_m=h,common=ok.sum(),exact_valid=a[:,9].sum(),sample_valid=b[:,9].sum(),
                    altered=(a[ok,:9]!=b[ok,:9]).sum(),max_change=(a[ok,:9]-b[ok,:9]).max(),
                    nominal_full_delta=(a[ok,0]==32).sum()-(b[ok,0]==32).sum()))
    t=pd.DataFrame(out);print(t.groupby('step_m').sum(numeric_only=True).to_string())
    t.to_csv(R/'analytic_check.csv',index=False)
def inputs(partial=False):
    base=D if partial else R
    frames=[]
    for file,label in [('short','regional'),('gp_short','z2')]:
        f=pd.read_csv(base/(file+'.csv')).copy()
        f['list_source']=label
        frames.append(f[['key','lon','lat','layer','row','col','list_source']])
    # Fixed sites first noted in interim batches. Retain to track selection changes.
    extra=[]
    for i,j,k in [(3742,9010,2),(3744,9009,2),(2563,10173,2),(4831,7939,1),(5109,6856,1),(2545,9945,2),(3332,9522,2),(6873,5420,1),(5448,6589,1),(5805,5910,1),(3398,9397,2),(2493,10309,2),(2566,10175,2)]:
        x,y=geo(i,j)
        extra.append(dict(key=f'V{i:04d}-{j:05d}',row=i,col=j,lon=x,lat=y,layer=k,list_source='interim'))
    frames.append(pd.DataFrame(extra))
    t=pd.concat(frames).drop_duplicates('key').reset_index(drop=True)
    # Reconstruct full precision centres and Z2 columns.
    t['lon'],t['lat']=geo(t.row,t.col)
    return gp.positions(t)
def assess(f,bed,rows,r,m=12,rep=311):
    i,j=r.row,r.col
    l,dx,dy,theta=rows[i,:4]
    z=bed[i-40:i+41,j-40:j+41].copy()
    good=np.isfinite(z)
    smooth=gaussian_filter(np.where(good,z,0.),.7)/np.maximum(.0001,gaussian_filter(good.astype('f'),.7))
    smooth[~good]=np.nan
    sets={}
    for case,sweep in [('box',15),('narrow',5),('wide',15),('move',15),('tall',15),('blur',15)]:
        q=layouts('box'if case in ['narrow','blur']else case,m,rep)
        seeds=qmc.Sobol(d=7+K*2,scramble=True,seed=7324+rep).random_base2(m)
        q[:,0]=q[:,0]*sweep/15+theta
        q[:,1]=1600+200*seeds[:,6]
        q[:,2:4]*=q[:,1,None]/1700
        sets[case]=q
    if r.layer==2:
        for key,q in gp.base(m,rep):sets['gp_'+key]=gp.design(r,key,q)
    out=[]
    for name,q in sets.items():
        a=simulate(f,smooth if name=='blur'else z,40,40,dx,dy,q)
        data=regional.outcomes(a)
        b=dict(zip(('n full high envelope cross both most most_high most_env most_cross most_both sum sum_env sum_both').split(),data.tolist()))
        out.append(dict(key=r.key,rep=rep,case=name,**b))
    return out
def main(partial=False,nt=3):
    t=inputs(partial)
    print(len(t),'centres',flush=True)
    z=dem();rows=gc();f=analytic()
    def work(r):
        path=CUT/(r.key+'.json')
        if not path.exists():
            out=[]
            for rep in [311,312,313,314]:
                out.extend(assess(f,z,rows,r,m=12,rep=rep))
            path.write_text(json.dumps(out))
        return json.loads(path.read_text())
    s=time.time();v=[]
    with ThreadPoolExecutor(max_workers=nt)as pool:
        for j,p in enumerate(pool.map(work,t.itertuples())):
            v+=p
            if j%5==0:print(j+1,'elapsed',round(time.time()-s,2),flush=True)
    d=D if partial else R
    a=pd.DataFrame(v);a.to_csv(d/'precise_reps.csv',index=False)
    a['pct']=a.full*100/a.n
    se=a.groupby(['key','case']).pct.std()/2
    b=a.drop(columns=['rep','pct']).groupby(['key','case']).sum()
    b['se_pp']=se
    for m in ['full','high','envelope','both','most']:b[m+'_pct']=100*b[m]/b.n
    b=b.reset_index().merge(t[['key','list_source','lon','lat','layer']],on='key')
    b.to_csv(d/'precise.csv',index=False,float_format='%.6f')
    print(b.pivot(index='key',columns='case',values='full_pct').round(2).to_string())
if __name__=='__main__':check();main('--partial'in sys.argv)
