"""Direct field ray reconstruction, tolerance and symmetry checks."""
from .fields import *
from scipy.ndimage import map_coordinates
def direct(z,dx,dy,w,step=5.):
    def bed(x,y):return map_coordinates(z,[np.atleast_1d(y)/dy+40,np.atleast_1d(x)/dx+40],output=float,order=1)
    fail=[]
    for q,ang in enumerate([w[0],w[0]+w[4]]):
        ux=np.cos(ang);uy=np.sin(ang)
        line=w[2+q];ca=[]
        for x,y,h in w[5:].reshape(-1,3):
            miss=np.ones(7,bool)
            start=bed(x,y)[0]+h
            for j in range(-3,4):
                dist=line+w[1]*j-(x*ux+y*uy)
                if abs(dist)>1000:continue
                px=x+ux*dist;py=y+uy*dist
                end=bed(px,py)[0]
                pos=np.arange(-1000.,1001.,50)
                env=(bed(px+uy*pos,py-ux*pos)-end-.1*abs(pos)).max()
                t=np.linspace(0,1,int(np.ceil(abs(dist)/step))+1)
                floor=bed(x+t*ux*dist,y+t*uy*dist)
                def see(alt):return np.all(floor<=t*(end+alt)+(1-t)*start)
                near=lambda alt: np.hypot(end+alt-start,dist)<=1000.
                good=see(150)
                taller=see(150+env)
                miss&=~np.array([good,see(125),see(200),taller,near(150) and good,abs(dist)<=900 and good,near(150+env) and taller])
            ca.append(miss)
        fail.append(np.array(ca))
    return np.r_[fail[0].sum(0),fail[1][:,0].sum(),np.sum(fail[0][:,0]&fail[1][:,0]),1]
def main():
    f=build();z=dem();rows=gc();a=layouts('box',6)
    bed=np.zeros((81,81),np.float32);dx=118.;dy=117.
    res=simulate(f,bed,40,40,dx,dy,a)
    assert (res[:,:9]==0).all()
    bed[:,:]=np.arange(81)*50
    res=simulate(f,bed,40,40,dx,dy,a)
    assert (res[:,[0,1,2,3,7,8]]==0).all()
    bed[:,43]+=240.
    res=simulate(f,bed,40,40,dx,dy,a)
    assert res[:,0].sum()>0 and (res[:,7]<res[:,0]).any()
    for w,r in zip(a[:16],res):assert np.array_equal(direct(bed,dx,dy,w),r)
    bed[40,40]=np.nan
    res=simulate(f,bed,40,40,dx,dy,a)
    assert (res[:,9]==0).any()
    testcases=[c for c in cases()if c[0] in ['H003','H010','H004','H005','H024','H008','FE0019','L1-5','S','N']]
    details=[]
    for c in testcases:
        key,lon,lat=c
        y,x=pix(lon,lat);i,j=round(y),round(x);dx,dy=rows[i,1:3]
        sub=z[i-40:i+41,j-40:j+41].copy()
        base=layouts('wide',9)
        vals=runone(f,z,rows,c,base,5.)
        fine=runone(f,z,rows,c,base,.5)
        b=(vals[:,9]==1)&(fine[:,9]==1)
        assert np.array_equal(vals[:,9],fine[:,9])
        first=np.flatnonzero(b)[:8]
        for w,r in zip(base[first].copy(),vals[first]):
            w[0]+=rows[i,3];w[5::3]+=(x-j)*dx;w[6::3]+=(y-i)*dy
            assert np.array_equal(direct(sub,dx,dy,w),r)
        z1=np.abs(vals[b,:9]-fine[b,:9])
        details.append([key,b.sum(),len(first),z1.max(),z1.sum(),(z1>0).sum(),z1.size,
              ((vals[b,0]==K)!=(fine[b,0]==K)).sum()])
    df=pd.DataFrame(details,columns='key valid python_matches max_target_delta sum_abs changed_counts counts total_loss_changed'.split())
    print(df.to_string(index=False))
    df.to_csv(R/'field_checks.csv',index=False)
if __name__=='__main__':main()
