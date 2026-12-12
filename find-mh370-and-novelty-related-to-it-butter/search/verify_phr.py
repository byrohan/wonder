"""Independent table crosschecks, using the 12 main-article examples as a second index."""
from .texture import *
from .short_drift import integrate,FRANCE,CRASH

def check():
    tab=objects();t=pd.read_csv(R/'phr_texture.csv')
    assert (tab.grade==5).sum()==12 and (tab.grade==4).sum()==27
    s=pd.read_csv(R/'phr_points.csv')
    assert s.loo_px.notna().sum()==57 and s.loo_px.max()<2
    # Re-identify the 12 main text screenshots by average absolute display discrepancy.
    def reduced(rgb):return np.asarray(Image.fromarray(rgb.astype("uint8")).resize((150,81),Image.Resampling.BOX),dtype=float)
    app=[(scene,k,reduced(im))for scene,k,page,idx,im in panels()]
    out=[]
    expected=[(1,1),(3,7),(3,10),(4,2),(4,3),(4,4),(4,5),(4,6),(4,18),(4,19),(4,26),(4,27)]
    with doc()as p:
        for pg in range(20,25):
            for n,desc in enumerate(p[pg-1].get_images()):
                d=p.extract_image(desc[0])
                a=np.asarray(Image.open(BytesIO(d['image'])).convert('RGB'),dtype=float)
                a=reduced(a)
                opt=sorted((np.mean(abs(a-im)),scene,k)for scene,k,im in app)
                assert opt
                diff,i,j=opt[0]
                assert (i,j)==expected[len(out)],(pg,n,opt[:2])
                assert tab[(tab.scene==i)&(tab.point==j)].grade.item()==5
                out.append(dict(page=pg,order=n,scene=i,point=j,display_error=diff,other_error=opt[1][0]))
    b=pd.DataFrame(out)
    assert len(b)==12
    b.to_csv(R/'phr_repeats.csv',index=False,float_format='%.4f')
    print(b.to_string(index=False))
    # Geodetic check using local coordinates for every grade 5 marker.
    pts=tab[tab.grade==5]
    fn=local(91.355,-34.452).transform
    xy=np.column_stack(fn(pts.lon,pts.lat))
    small=pdist(xy)<500
    assert small.sum()==6
    assert abs(pdist(xy)[small].max()-251.285)<.001
    p=pd.read_csv(R/'phr_rewind.csv')
    # Repeat all diameter tests at a 20 minute time step.
    q=tab[(tab.scene==4)&tab.point.between(2,5)]
    a=[]
    for r in p.itertuples():
        x,y=integrate(q.lon.values,q.lat.values,FRANCE,CRASH,(r.depth,r.pct/100,r.turn),r.model,step=1/3,cen=r.time_offset)
        xy=np.column_stack(local(x.mean(),y.mean()).transform(x,y))
        a.append(pdist(xy).max())
    p['fine_diameter_m']=a
    print(p.loc[abs(p.fine_diameter_m-p.diam_m)>=1,["model","time_offset","depth","pct","turn","diam_m","fine_diameter_m"]].round(5).to_string(index=False))
    dif=p.fine_diameter_m-p.diam_m
    print('max diameter change in m',abs(dif).max())
    for critical in [200,251.285,600]:
        flips=(p.diam_m<critical)!=(p.fine_diameter_m<critical)
        print(critical,int(flips.sum()))
    p[['model','time_offset','depth','pct','turn','diam_m','fine_diameter_m']].to_csv(R/'phr_resolution.csv',index=False,float_format='%.6f')
if __name__=='__main__':check()
