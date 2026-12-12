"""Where is the R38 rectangle relative to mapped blocks and stated tasking?"""
import numpy as np
from stripcheck import AB,A,B,P,BACK,BOX,L
from blocks import corners
from contacts import contacts
from survey_arc import closest,ga,smooth
from grid import GEOD
from evidence import export

def run():
    c=corners()
    southwest,northeast=np.array([P.transform(*c[i,'NW']) for i in (13,12)])
    # Signed perpendicular distance by triangle area, station by distance
    # from the SW end to the projection onto the infinite boundary.
    d=northeast-southwest
    length=np.linalg.norm(d)
    pts={'start':AB[0],'end':AB[1]}
    notes={}
    for f in contacts():
        k=f['CONTACT_RE']
        if k not in ('FE0194','FE0196'):continue
        pts[k]=f['lonlat']
        notes[k]=(f['BLOCK_NO'],f['ACOUSTIC_S'].split('\\')[-1])
    rows=[]
    for k,xy in pts.items():
        v=np.array(P.transform(*xy))-southwest
        cross=(d[0]*v[1]-d[1]*v[0])/length
        station=np.sqrt(max(0,v@v-cross**2))*np.sign(d@v)
        block,file=notes.get(k,('',''))
        rows.append(dict(name=k,east=round(xy[0],7),north=round(xy[1],7),station_m=round(station,2),
                  cross_m=round(cross,2),reported=block,file=file))
        print(rows[-1])
    export('strip_grid',rows)
    # <=100 m steps on the centreline. Every point in this 500 m wide box
    # is within 255 m in map coordinates and <260 m on the ground of a sample.
    # Use triangle inequality to bracket even points between the samples.
    stations=np.linspace(A,B,int(np.ceil(L/100))+1)
    xy=np.array(BACK.transform(*stations.T)).T
    rows=[]
    for name,m in [('GA',ga()),('GA_smoothed',smooth(ga()))]:
        dist=np.array([closest(m,p) for p in xy])
        assert np.all(dist>0)
        lo,hi=dist.min()-260,dist.max()+260
        rows.append(dict(method=name,n=len(xy),step_m=round(L/(len(xy)-1),3),
            centre_min_nm=round(dist.min()/1852,5),centre_max_nm=round(dist.max()/1852,5),
            lower_nm=round(lo/1852,5),upper_nm=round(hi/1852,5),
            outside20_m=round(lo-20*1852,2),inside25_m=round(25*1852-hi,2)))
        print(rows[-1])
    export('strip_distances',rows)
    print('corner latitudes',BACK.transform(*BOX.T)[1])
    print('lat envelope +260m',xy[:,1].min()-.0025,xy[:,1].max()+.0025)
if __name__=='__main__':run()
