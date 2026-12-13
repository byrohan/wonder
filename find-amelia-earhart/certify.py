"""Prove a conditional gap by separating projections, without buffering or clipping.

For each time interval consider only extreme velocities, endpoint times,
endpoint origins and observation vertices. Find even one unit normal whose
minimum projected separation exceeds the thresholds. The choice of normal
may differ by interval. Failing the test says nothing about reachability.
"""
import numpy as np
from fleet import (DIGEST,route,legs,CLOCK,MASKS,SHIFT,REF_XY,LINE,unit,HOURS)
from lexington import scenarios

VEL=np.array([scenarios()[k] for k in ("print","16 rows","drop DR")])


def pieces(tracks):
    for k,p in tracks.items():
        q=legs(p,False)[0]
        for j,(a,b) in enumerate(zip(q,q[1:])):
            yield k,j,[(a[0],a[1:][None]),(b[0],b[1:][None])]
    for k,t in CLOCK.items():
        # Permit any vertex at either time. A separating normal for these
        # also covers the entire convex hull, including any map concavities.
        v=np.asarray(MASKS[k].exterior.coords)[:-1]
        yield k,0,[(u,v) for u in t+SHIFT]


def prove(tracks,lo,hi,vel=VEL,speed_error=0.,radius=7.,resolution=.25):
    x=REF_XY+np.array([lo,hi])[:,None]*LINE
    test=unit(np.arange(0.,360.,resolution))
    assert np.max(np.abs(np.linalg.norm(test,axis=1)-1))<1e-10
    minval={}
    for k,j,ends in pieces(tracks):
        # Candidate vector directions from target to observer. Test all
        # if a cheap direction near the centroid is insufficient.
        rel=[]
        uncertainty=[]
        for t,pos in ends:
            diff=(pos[:,None,None,:]-x[None,:,None,:]-t*vel[None,None,:,:]).reshape(-1,2)
            rel.append(diff)
            uncertainty.append(np.full(len(diff),t*speed_error))
        r=np.concatenate(rel)
        u=np.concatenate(uncertainty)
        threshold=radius if k in DIGEST else 0.
        c=r.mean(axis=0)
        d=c/np.linalg.norm(c) if np.linalg.norm(c)>0 else np.array([1.,0.])
        value=np.min(r@d-u)-threshold
        if value<max(40,minval.get(k,(np.inf,))[0]):
            # Only the inner minimum must be bounded from below. A grid
            # cannot overstate the attainable separation.
            m=np.min(r@test.T-u[:,None],axis=0)-threshold
            i=np.argmax(m)
            if m[i]>value:
                value,d=m[i],test[i]
        if k not in minval or value<minval[k][0]:
            minval[k]=(value,j,np.degrees(np.arctan2(*d))%360,ends[0][0],ends[1][0])
    worst=sorted((float(v[0]),k,*v[1:]) for k,v in minval.items())
    return worst


def report(tracks,lo,hi,e=0.,show=3):
    results=prove(tracks,lo,hi,speed_error=e)
    print("Along",lo,hi,"NM, added velocity disk",e,"kt. Clearance beyond 7 NM ship / 0 air")
    for s,k,i,brg,a,b in results[:show]:
        print(f"{k:10s} {i:4d}  {s:7.3f} NM  normal {brg:6.2f}   t={a:6.2f}..{b:.2f} h")
    return results


def sharp(tracks):
    # Find the least additional speed budget that permits *any* encounter
    # for the single origin at +131 NM. No flight or track inflation here.
    x=REF_XY+131*LINE
    q=np.array(MASKS["15pm"].exterior.coords)
    p=q[4]-x
    t=(p@p)/(p@VEL[2])
    assert (SHIFT+CLOCK["15pm"])[0]<t<(SHIFT+CLOCK["15pm"])[1]
    v=p/t
    delta=v-VEL[2]
    eps=np.linalg.norm(delta)
    normal=delta/eps
    # The flight area is on the nonnegative side of the line through x.
    assert np.min((q-x)@normal)>-1e-9
    # Every velocity has projection <= -eps. No admissible path with
    # a smaller perturbation can reach this polygon at any positive time.
    assert np.max(VEL@normal)<=-eps+1e-12
    assert np.linalg.norm(x+t*v-q[4])<1e-8
    others=[z for z in prove(tracks,131,131,speed_error=eps) if z[1]!="15pm"]
    assert others[0][0]>4.7
    print("Critical added speed",eps,"kt, nearest other clearance NM",round(others[0][0],3))
    print("Touching 15pm at",t,"hours, velocity",v,
          "speed/course",np.linalg.norm(v),np.degrees(np.arctan2(*v))%360)
    # Give a strict interior example too.
    import shapely as shp
    w=VEL[2]+np.array([-.01935,-.02766])
    z=x+(SHIFT+CLOCK["15pm"].mean())*w
    assert MASKS["15pm"].contains(shp.Point(z))
    print("Interior perturbation",np.linalg.norm(w-VEL[2]),"kt")
    return eps


def main():
    tracks={k:route(k) for k in DIGEST}
    print("origin",REF_XY,"velocity hypotheses",VEL)
    for s in (110,131,143):
        x,y=REF_XY+s*LINE
        print("point",s,"lat N",y/60,"long W",180-x/60)
    for lo,hi,e in [(110,143,0),(131,131,0),(130,140,.02),(131,131,.02)]:
        res=report(tracks,lo,hi,e)
        swan=next(s for s,k,*_ in res if k=="SWAN")
        print("Swan lower bound",round(swan,3))
        assert swan>100 and res[0][0]>3.
        if lo==hi==131 and e==0:
            assert res[0][0]>10.6
    sharp(tracks)


if __name__=="__main__":
    main()
