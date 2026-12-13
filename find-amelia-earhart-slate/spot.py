"""Inspect two port tracks at the first opposing contact from opposite.py."""
import numpy as np
import cv2
from project import register,R,J,S,POINT,maps,cart,contrast,corr,Line,inventory


def match(t,x,b,minimum):
    p,q=np.mgrid[-R:R+1,-R:R+1]
    a=corr(x,b,t,np.hypot(p,q)>=minimum)
    j=np.unravel_index(a.argmax(),a.shape)
    return np.array(j)-J,a[j]


def inspect(line,centre,template,offset,speed,sd,gap):
    u,m,xy,beam,h=cart(line,centre,speed,sd)
    z,valid=contrast(u,m)
    d,coef=match(template,-z,valid,gap)
    at=d+offset
    loc=at[1]-1j*at[0]
    along=(loc-xy)*np.conj(beam)
    step=line.interval[0]*speed/2
    near=np.argmin(abs(along.imag))
    expected=np.hypot(along[near].real,h[near])/step
    rows=np.flatnonzero(abs(along.imag)<18.)
    col=np.arange(int(expected)-600,int(expected)+601)
    dist=np.sqrt(np.maximum(0.,(step*col)**2-h[rows,None]**2))
    positions=xy[rows,None]+beam[rows,None]*dist
    amp=cv2.blur(line.a,(17,3))[np.ix_(rows,col)]
    ii,jj=np.unravel_index(np.where(abs(positions-loc)<=12.,amp,-1).argmax(),amp.shape)
    i,j=rows[ii],col[jj]
    peak=amp[ii,jj]
    off=positions[ii,jj]-loc
    local=line.a[i-32:i+33,j-350:j+351]
    bg=np.median(local)
    print('echo',line.uid,speed,sd,gap,'shift',*d,'fit',round(float(coef),3),
          'target dr dc',*at,'ping sample',int(line.ping[i]),j,
          'error m',np.round([-off.imag,off.real,abs(off)],2),'db re median',
          round(20*np.log10(peak/bg),2),'alt',line.alt[i],'heading',line.heading[i])


if __name__=='__main__':
    register()
    uid,r,c=POINT
    centre=inventory()[uid].locate(r,c)
    a,b=list(maps(centre))
    pair=Line(355624,channel=0),Line(355607,channel=0)
    for gap in [45,60,75,90]:
        d,coef=match(a[1],b[1],b[2],gap)
        print('image shift',gap,d,'cross image r',round(float(coef),3))
        for line,obj,offset in zip(pair,[a,b],[(0,0),d]):
            for speed,sd in [(1500,4),(1538,4),(1500,8)]:
                inspect(line,centre,obj[1],offset,speed,sd,gap)
