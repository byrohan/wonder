"""How much of each public blank lies away from data-bearing native pixels?"""
from grid import *
from evidence import export
from scipy.spatial import cKDTree
import shapely

def scene(site,d):
    # Rectangle +/-0.04 degrees around the lookup. The limit is much wider
    # than the two sampling regions plus any tested registration movement.
    x0,y0=SITES[site]
    f=local(x0,y0)
    g=shapes('records')[site]
    n=25000
    x=(np.arange(-1250,1251)+np.floor(x0*n)+.5)/n
    y=(np.arange(-1250,1251)+np.floor(y0*n)+.5)/n
    r,c=np.where(contains_xy(g,x[None,:],y[:,None]))
    point=np.c_[*f.transform(x[c],y[r])]
    assert len(point)=={6:90591,7:55335}[site]
    assert np.linalg.norm(point,axis=1).max()<1800
    dist=np.zeros((len(point)+1,len(d)))
    where=np.vstack([[0.,0.],point])
    for j,(k,s) in enumerate(d.items()):
        a,b=s.index(x0-.04,y0+.04)
        h,w=s.index(x0+.04,y0-.04)
        a,b=max(0,a),max(0,b)
        h,w=min(h+1,s.height),min(w+1,s.width)
        dist[:,j]=1500
        if h<=a or w<=b:continue
        data=s.read(1,window=Window(b,a,w-b,h-a))
        yy,xx=np.where((data>0)&(data<=255))
        if len(yy)==0:continue
        u,v=s.transform*(xx+b+.5,yy+a+.5)
        e,north=f.transform(u,v)
        # Include every positive native centre, not just cell boundaries.
        xy=np.c_[e,north]
        dd=cKDTree(xy).query(where)[0]
        dist[:,j]=np.minimum(dd,1500)
    return dist,g
def main():
    d=open_all()
    rows=[]
    for site in [7,6]:
        vals,g=scene(site,d)
        print(site,'nearest native centres capped 1500 m',dict(zip(d,vals[0])))
        # WGS84 pixel diagonals at these locations are <8 m. Subtract
        # 4 m for the cell's extent and a further 1 m for rounding and projection.
        clearance=vals.min(axis=1)-5
        radius=clearance[0]
        assert radius>340
        area=abs(GEOD.geometry_area_perimeter(g)[0])*1e-6
        for shift in (0,25,50,100,150,200,250,300,350):
            survive=(clearance[1:]>shift).sum()
            rows.append(dict(code={7:'S',6:'N'}[site],shift_m=shift,
                    n=len(vals)-1,retained=survive,fraction=round(survive/(len(vals)-1),6),
                    approx_km2=round(area*survive/(len(vals)-1),5),
                    reference_safe_radius_m=int(np.floor(radius-shift))))
        print(rows[-6])
    export('image_margins',rows)
if __name__=='__main__':main()
