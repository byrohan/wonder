"""Conditional separation for every dated frame, including those without coordinates."""
from footprints import *

def bounds():
    seen=records()
    sheet=load_workbook(BytesIO(fetch('nz.xlsx',EXCEL,expected=HASH)),read_only=True,data_only=True).active
    c=catalogue('pan')
    output=[]
    for date,poly in zip(sorted(c.date.unique()),strip_polys(c)):
        located=seen[seen.stamp.dt.strftime('%Y-%m-%d')==date]
        dates=c[c.date==date].time
        a,b=dates.min(),dates.max()
        # Add one minute either way, well beyond the start-time spread of the parts.
        dist=np.array([near(x,y,poly) for x,y in zip(located.lon,located.lat)])
        # Check that the speed and combined positioning budget do not immediately
        # contradict known coordinate pairs. This is necessary but not sufficient.
        for p in located.itertuples():
            for q in located.itertuples():
                d=GEOD.inv(p.lon,p.lat,q.lon,q.lat)[2]/1000
                assert d <= 5+0.25*abs((p.stamp-q.stamp).total_seconds())
        for fn,la,lo,stamp in list(sheet.values)[1:]:
            if not fn[2:12]==date:
                continue
            t=dt.datetime.strptime(stamp,'%Y:%m:%d %H:%M:%S:%f')
            gap=max(abs((t-a).total_seconds()),abs((t-b).total_seconds()))+60
            # D(object, footprint at photo time) >= D(anchor, footprint)
            #  - air travel to frame - combined anchor/pointing/footprint allowance.
            delta=abs((located.stamp-t).dt.total_seconds()).to_numpy()
            j=int(np.argmax(dist-0.25*delta))
            lo_km=dist[j]-0.25*delta[j]
            output.append(dict(date=date,photo=int(fn[-10:-4]),located=la is not None,
                               anchor=located.photo.iloc[j],seconds=delta[j],anchor_km=dist[j],
                               camera_bound_km=lo_km,elapsed_s=gap))
    return pd.DataFrame(output)

def stress(o):
    rows=[]
    for date,g in o.groupby('date'):
        for allowance in (5,10,20):
            for clock in (0,1,4,8):
                elapsed=g.elapsed_s+clock*3600
                for speed in (0.5,1,1.5,2):
                    d=g.camera_bound_km-allowance-speed*elapsed/1000
                    rows.append(dict(date=date,frames=len(g),allowance_km=allowance,clock_h=clock,
                                     drift_mps=speed,closest_photo=g.photo.loc[d.idxmin()],
                                     min_remaining_km=d.min(),not_excluded=int((d<=0).sum()),
                                     min_speed_mps=((g.camera_bound_km-allowance)*1000/elapsed).min()))
    return pd.DataFrame(rows)

if __name__=='__main__':
    b=bounds()
    s=stress(b)
    b.to_csv(R/'reach.csv',index=False,float_format='%.6f')
    s.to_csv(R/'reach_stress.csv',index=False,float_format='%.6f')
    print(b.groupby('date').agg({'photo':'size','located':'sum','camera_bound_km':'min'}))
    print(s[(s.clock_h.isin([1,4]))&(s.allowance_km==10)].to_string(index=False))
    assert len(b)==54 and b.loc[b.date=='2014-03-29','camera_bound_km'].min()>35.8
