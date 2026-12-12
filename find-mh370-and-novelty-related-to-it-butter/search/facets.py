"""Test whether the southern visibility result depends on bilinear interpolation.
Tessellate each native cell along the same diagonal, then reverse it. Step 1 m.
"""
from .alternatives import *
from .fields import ct,subprocess,Path,build
from types import SimpleNamespace
def mesh(diagonal):
    src=Path('search/fields.cpp').read_text()
    text=src[:src.index('        return ((1-y)')]+'''
        const double a=p[0],b=p[1],c=p[n],d=p[n+1];
        if(!std::isfinite(a+b+c+d))return NAN;
        if(DIAGONAL==1){
            if(x>=y)return a+(b-a)*x+(d-b)*y;
            return a+(d-c)*x+(c-a)*y;
        }
        if(x+y<=1.)return a+(b-a)*x+(c-a)*y;
        return d+(c-d)*(1.-x)+(b-d)*(1.-y);
'''.replace('DIAGONAL',str(diagonal))+src[src.index('    }\n};'):]
    p=D/f'facets{diagonal}.cpp';p.write_text(text)
    lib=p.with_suffix('.so')
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC',str(p),'-o',str(lib)],check=True)
    f=ct.CDLL(str(lib.resolve())).trials
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_double,ct.c_double,ct.c_void_p,ct.c_int,ct.c_int,ct.c_double,ct.c_void_p]
    f.restype=None
    return f
def main(partial=False):
    root=D if partial else R
    rows=gc();bed=dem()
    methods={'NW-SE':mesh(1),'NE-SW':mesh(2),'bilinear':build('facets0.so')}
    jobs=[]
    for key in SITES:
        i,j=map(int,key[1:].split('-'))
        r=SimpleNamespace(i=i,j=j,offset=pos(geo(i,j)))
        for case in ['fitted','interleave','wide']:
            for m in methods:jobs.append((key,r,case,m))
    def work(job):
        key,r,case,m=job
        i,j=r.i,r.j
        z=bed[i-40:i+41,j-40:j+41].copy()
        masks=[]
        for rep in [986,987,988,989]:
            x=simulate(methods[m],z,40,40,*rows[i,1:3],fit(rep,r,case),step=1.)
            masks.append(x[x[:,9]==1])
        q=np.vstack(masks)
        n=len(q)
        info=dict(key=key,case=case,method=m,n=n)
        for k,ix in [('full',0),('high',2),('raised',3),('slant',4),('both',8)]:
            info[k]=int(np.sum(q[:,ix]==32));info[k+'_pct']=info[k]*100/n
        return info
    with ThreadPoolExecutor(max_workers=3)as pool:a=pd.DataFrame(list(pool.map(work,jobs)))
    a.to_csv(root/'facets.csv',index=False,float_format='%.6f')
    print(a[a.key==SITES[0]].round(3).to_string(index=False))
if __name__=='__main__':main('--partial'in sys.argv)
