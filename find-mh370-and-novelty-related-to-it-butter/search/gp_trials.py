"""Previous line geometry as a control at newly indexed Go Phoenix positions."""
from .relight import *
from .support import measure
from .terrain_grid import KEYS
from stripcheck import P,BACK
from grid import SITES
from scipy.stats import theilslopes
from . import phoenix_forms as forms
AZ=45.432001
BT=np.deg2rad(AZ)
DIR=np.array([np.sin(BT),np.cos(BT)])
NW=np.array([-DIR[1],DIR[0]])
ZERO=np.array(P.transform(*SITES[6]))-27.644*NW
def z2(x,y):
    pts=np.column_stack(P.transform(x,y))-ZERO
    return pts@DIR,pts@NW
def posline(num):
    # Even lines SE from L2, odd lines NW from L1.
    return 1600.*np.where(num%2==0,3-num/2,2.5+num/2)
def table():
    t=pd.read_csv(R/'gp_forms.csv')
    t['along'],t['nw6']=z2(t.lon,t.lat)
    t['plan']=posline(t.line)
    t['projected']=t.nw6-t.plan
    t['err_m']=abs(t.projected)-t.range_m
    t['line_error']=t.projected-t.signed_m
    return t
def make_all(t):
    layers=open_all()
    for j,row in enumerate(t.itertuples()):
        dest=CACHE/(row.key+'.json')
        make(row.key,row.lon,row.lat,'gp',layers)
        if not dest.exists():
            a=measure(row.lon,row.lat,layers)
            dest.write_text(json.dumps(a,default=lambda z:z.item()))
        if j%10==0:print('native',j,flush=True)
    for s in layers.values():s.close()
def run(partial=False):
    t=table()
    make_all(t)
    cols=[]
    for r in t.itertuples():
        v=json.loads((CACHE/(r.key+'.json')).read_text())
        row=dict(pixel_m=v['gp_nearest'],margin_m=v['gp_missing'],sd=v.get('gp_sd',np.nan),median=v.get('gp_median',np.nan),
          populated=v['gp_pos150']/max(1,v['gp_n150']),extra_m=min(v[k+'_nearest']for k in ('tow','dhj','auv')))
        a=np.load(TILES/(r.key+'.npy'))
        s=estimate_phase(package(r.key),spacing=1600)
        row.update(s)
        row['stripe_m']=hidden(r.key)[-1]
        row['near243']=(a[570:630,570:630]==243).mean()
        cols.append(row)
    z=pd.concat([t,pd.DataFrame(cols)],axis=1)
    z.to_csv(R/'gp_comparison.csv',index=False,float_format='%.7f')
    print(z[['key','line','projected','range_m','signed_m','err_m','line_error','pixel_m','margin_m','extra_m','across_all_loc','across_all_amp']].round(2).to_string(index=False))
    u=z[z.line_error.notna()]
    print('signed',len(u),'within 150m',sum(abs(u.line_error)<=150),'median',abs(u.line_error).median(),'right',(u.projected*u.signed_m>0).sum())
    print('all',len(z),'extra within 500m',(z.extra_m<=500).sum(),'missing gp',(z.pixel_m>5).sum())
    for label,q in [('singles',u),('all',z)]:
        for flip in [0,800]:
            ang=circular(q.across_all_loc+flip,1600)
            print(label,flip,'nominal plan median',abs(circular(ang-q.projected,1600)).median(),'signed median',abs(circular(ang-q.signed_m,1600)).median())
if __name__=='__main__':run()
