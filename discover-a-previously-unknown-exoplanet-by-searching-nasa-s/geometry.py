"""Test whether transit shapes are compatible with the assumed primary.

Use a spherical star, quadratic limb darkening, a dark disk, a locally
straight path and numerical integration over finite exposures. This is a
shape diagnostic, not a Bayesian measurement of planet size.
"""
from physical import *
from scipy.optimize import minimize
from numpy.polynomial.legendre import leggauss
from scipy.integrate import cumulative_trapezoid
from shortcheck import sc_events
X,W=leggauss(28)
U=np.linspace(0,1,311)

def loss(z,r,u1,u2):
    # Integrate blocked azimuth on concentric stellar annuli.
    z=np.maximum(1.e-10,z[:,None])
    a=np.maximum(0,z-r);b=np.minimum(1,z+r)
    rho=(a+b)/2+(b-a)/2*X
    mu=np.sqrt(np.maximum(0.,1.-rho*rho))
    angle=np.arccos(np.clip((rho*rho+z*z-r*r)/(2*rho*z),-1.,1.))
    intensity=1.-u1*(1.-mu)-u2*(1.-mu)**2
    return ((angle*intensity*rho)@W)*(b-a).ravel()/np.pi/(1-u1/3-u2/6)

def curve(t,r,impact,T,u1,u2,cad):
    # T is the first-to-fourth-contact duration.
    z=np.sqrt(impact**2+((1+r)**2-impact**2)*U*U)
    f=loss(z,r,u1,u2)*1e6
    cs=cumulative_trapezoid(f,U*T/2,initial=0.)
    def integral(x):
        return np.sign(x)*np.interp(abs(x),U*T/2,cs)
    return (integral(t+cad/2)-integral(t-cad/2))/cad

def prepare(k,field,short_cadence):
    r=lead(k)
    p,e,d=[r[x] for x in ('period','epoch','duration')]
    if short_cadence:
        t,y,s,ids=sc_events(k,'PDCSAP_FLUX' if field=='pdc' else 'SAP_FLUX',outer=4.5).T
        cad=CAD/30
    else:
        seg=segments(k,r,field,outer=max(.185/d,3.6),strict=True)
        dat=[]
        for t0,y0,s0,cycle,q in seg:
            dat.append(np.column_stack((t0-(e+cycle*p),y0,np.full(len(y0),s0),np.full(len(y0),cycle))))
        t,y,s,ids=np.vstack(dat).T
        cad=CAD
    return p,e,d,t,y,s,ids,cad

def models(k,field='sap',short_cadence=False):
    p,e,d,t,y,s,ns,cad=prepare(k,field,short_cadence)
    rstar,mstar,teff=host(k)
    a=groups()[k]['arch'][0]
    u1=num(a['u1']);u2=num(a['u2'])
    au=(mstar*(p/365.25)**2)**(1/3)
    duration=p/np.pi*(.00465047*rstar/au)
    ids=np.unique(ns,return_inverse=True)[1]
    def add(x):return np.bincount(ids,weights=x)
    size=add(np.ones(len(t)));x=t-(add(t)/size)[ids]
    norm=add(x*x)
    def project(v):return v-(add(v)/size)[ids]-x*(add(x*v)/norm)[ids]
    w=1./np.clip(s,np.median(s)*.8,np.median(s)*1.7)**2
    y=project(y)
    w*=max(len(t)-2*len(size),1)/((w*y)@y)
    nmax=np.max(np.abs(ns))
    def improvement(pred):
        v=project(pred)
        return -(w*v)@(2*y+v)
    def test(variables,speed):
        lograd,chord,shift,slope=variables
        rp=np.exp(lograd)/(rstar*109.08)
        b=(1+rp)*np.sqrt(max(0.,1.-chord**2))
        width=duration*(1+rp)*chord/speed
        pred=curve(t-d*(shift+slope*ns/nmax),rp,b,width,u1,u2,cad)
        return -improvement(pred)
    bests=[]
    for speed in [1.,1.5,2.,3.]:
        for cap in [2.5,16.]:
            best=None
            fit0=json.load(open(D/f'fit{k}.json'))
            dt=(fit0['epoch']-e)/d
            drift=(fit0['period']-p)*nmax/d
            guess=min(.99,speed*fit0['duration']/duration)
            for rad,chord in [(.68,guess),(min(cap,2.1),guess*.85),(min(cap,9.),guess*.9),(.8,min(.97,guess*.60))]:
                init=[np.log(rad),chord,dt,drift]
                bds=[(np.log(.05),np.log(cap)),(.02,1.),(-.65,.65),(-.7,.7)]
                res=minimize(test,init,args=(speed,),bounds=bds,method='L-BFGS-B',options=dict(maxiter=95,ftol=1e-8))
                if best is None or res.fun<best.fun:best=res
            lograd,chord,shift,slope=best.x
            radius=np.exp(lograd)
            rp=radius/(rstar*109.08)
            b=(1+rp)*np.sqrt(max(0.,1.-chord**2))
            width=duration*(1+rp)*chord/speed
            bests.append(dict(speed=speed,cap=cap,r_earth=radius,b=b,duration_h=24*width,period=p+d*slope/nmax,
                              epoch=e+d*shift,delta_chi2=-best.fun,n=len(size)))
    return bests
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('ids',type=int,nargs='+')
    ap.add_argument('--short',action='store_true')
    opts=ap.parse_args()
    for k in opts.ids:
        for field in ['sap','pdc']:
            m=models(k,field,opts.short)
            path=D/('geometry-'+str(k)+'-'+field+('-short' if opts.short else '')+'.json')
            path.write_text(json.dumps(m,indent=2))
            print(k,field,'short' if opts.short else 'long','speed cap radius b T14_h gain',flush=True)
            for r in m:
                print(' '.join(['%.3f'%r[x] for x in ('speed','cap','r_earth','b','duration_h','delta_chi2')]),flush=True)
