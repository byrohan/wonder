"""What is in both footprints, compatible with an arc AND robust across two current fields?"""
from .short_drift import *
from .worldview import records
def fit(x,y,which,name,step,cen,second):
    xx,yy=integrate(x,y,WV1,WV2,name,model=which,step=step,cen=cen)
    ok=sh.contains_xy(second,*ne(xx,yy))
    xx0=np.full_like(x,np.nan);yy0=np.full_like(y,np.nan)
    if ok.any():
        xx0[ok],yy0[ok]=integrate(x[ok],y[ok],WV1,CRASH,name,model=which,step=step,cen=cen)
    dd=np.full_like(x,np.inf);q=ok&np.isfinite(xx0+yy0)
    if q.any():dd[q]=np.maximum(abs(distance(xx0[q],yy0[q])),abs(distance(xx0[q],yy0[q],'ga')))
    return dict(x=xx,y=yy,ax=xx0,ay=yy0,d=dd,hit=ok)
def common():
    first,second=swaths()
    out=[];hits=[]
    for pitch,step,cen in [(250,1,.5),(250,3,.5),(250,1,0.),(125,1,.5)]:
        a,b=inside(first,pitch)
        either=[np.zeros(len(a),bool),np.zeros(len(a),bool)]
        bothseen=np.zeros(len(a),bool)
        for k in CONFIG:
            # It is sufficient to backtrack the subset inside both footprints.
            p,q=[integrate(a,b,WV1,WV2,k,model=which,step=step,cen=cen)for which in ['glob','g12']]
            g=sh.contains_xy(second,*ne(*p))
            h=sh.contains_xy(second,*ne(*q))
            either[0]|=g;either[1]|=h
            same=g&h;bothseen|=same
            row=dict(mode=k,pitch_m=pitch,step_hr=step,centre=cen,sampled=len(a),glob=g.sum(),g12=h.sum(),joint=same.sum())
            if same.any():
                r,s=[fit(a[same],b[same],which,k,step,cen,second) for which in ['glob','g12']]
                err=GEOD.inv(r['x'],r['y'],s['x'],s['y'])[2]*.001
                de=GEOD.inv(r['ax'],r['ay'],s['ax'],s['ay'])[2]*.001
                d=np.maximum(r['d'],s['d'])
                row.update(med_pair_spread_km=np.median(err),med_initial_spread_km=np.nanmedian(de),best_worst_km=np.min(d),
                       within10NM=(d<=18.52).sum(),within20NM=(d<=37.04).sum(),within25NM=(d<=46.3).sum(),
                       within50NM=(d<=92.6).sum(),within100NM=(d<=185.2).sum())
                if pitch==125:
                    for i in np.argsort(d)[:1]:
                        cells=[]
                        for j,(raw,pg) in enumerate(records()):
                            if j<10 and pg.covers(Point(a[same][i],b[same][i])):cells.append('A'+str(j+1))
                            if j>=10:
                                for rec,tag in [(r,'Bglob'),(s,'Bg12')]:
                                    if pg.covers(Point(rec['x'][i],rec['y'][i])):cells.append(tag+str(j-9))
                        hits.append(dict(mode=k,worst_arc=d[i],x=a[same][i],y=b[same][i],gx=r['x'][i],gy=r['y'][i],hx=s['x'][i],hy=s['y'][i],origin_sep=de[i],linked=' '.join(cells)))
            out.append(row)
        out.append(dict(mode='union',pitch_m=pitch,step_hr=step,centre=cen,sampled=len(a),glob=either[0].sum(),g12=either[1].sum(),joint=bothseen.sum()))
        print(pitch,step,cen,'both dates both models any common scenario',bothseen.sum(),bothseen.mean(),flush=True)
    pd.DataFrame(out).to_csv(R/'wv_intersection.csv',index=False,float_format='%.6f')
    t=pd.DataFrame(hits)
    print(t.round(2).to_string(index=False))
    t.to_csv(R/'wv_intersection_minima.csv',index=False,float_format='%.7f')
if __name__=='__main__':common()
