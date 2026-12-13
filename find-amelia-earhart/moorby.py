"""Two-sided time and speed test of the three R72 Moorby chronologies."""
from itertools import product
import numpy as np
from scipy.optimize import minimize,minimize_scalar
from certify import VEL
from fleet import REF_XY,LINE,route,unit

A=np.array([195.,194.])   # 03 14 N 176 45 W at 2100 GMT 5 July
T0=72+47/60
R=7.
P=REF_XY+np.array([110.,143.])[:,None]*LINE


def length(x):
    return float(np.linalg.norm(x))


def solve(T,B):
    def lower(v,w,c):
        # Combine projected lower bounds for consecutive sides, with positive
        # weights c and 1. A linear-fractional bound has extrema at endpoints.
        h=c*v+w
        m=R*length(h)+10*c+13
        values=[]
        for u,x,y in product((0.,T),P,VEL):
            q=x+(T0+u)*y
            values.append((c*v@(q-A)+w@(q-B)-m)/(c*u+T-u))
        return min(values)

    def point(x):
        u,p,b,c,h,k,V=x
        return P[0]+p*(P[1]-P[0])+(T0+u)*(VEL[0]*(1-b-c)+b*VEL[1]+c*VEL[2])+[h,k]

    def slack(x):
        u,p,b,c,h,k,V=x
        q=point(x)
        return np.array([1-b-c,R**2-(h*h+k*k),u*V+10-length(q-A),(T-u)*V+13-length(q-B)])

    sol=minimize(lambda x:x[-1],[T*.32,.8,.1,.8,4.,4.,14.],
                 bounds=[(.01,T-.01),(0,1),(0,1),(0,1),(-R,R),(-R,R),(1.,60.)],
                 method='SLSQP',constraints={'type':'ineq','fun':slack},
                 options={'ftol':1e-12,'maxiter':200})
    # Force a feasible witness independently of the optimizer's tolerances.
    x=sol.x.copy()
    x[2:4]/=max(1.,x[2]+x[3])
    x[4:6]/=max(1.,length(x[4:6])/R)
    u=x[0]
    q=point(x)
    upper=max((length(q-A)-10)/u,(length(q-B)-13)/(T-u))
    v=(q-A)/length(q-A)
    w=(q-B)/length(q-B)
    p=minimize_scalar(lambda c:-lower(v,w,c),bounds=(.1,4.),method='bounded',
                      options={'xatol':1.e-12})
    bound=lower(v,w,p.x)
    print('hours',T,'B',B,'equal-weight projections',round(lower(v,w,1),5))
    print('common speed lower and feasible upper kt',round(bound,6),round(upper,6),
          'weight',round(p.x,6))
    print('time after diversion, axis, velocity weights, observer offset and point',
          np.round([u,110+33*x[1],1-x[2]-x[3],*x[2:6],*q],5))
    assert -1e-7<=upper-bound<.001


if __name__=='__main__':
    z=route('ITASCA')
    for T in (12.75,13.75,15.):
        B=np.array([np.interp(T0+T,z[:,0],y) for y in z[:,1:].T])
        solve(T,B)
