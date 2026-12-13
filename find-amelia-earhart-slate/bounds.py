"""Sharp radio dependence envelope and maximin square choices."""
from itertools import product
import argparse
import numpy as np
from scipy.optimize import linprog
from dependence import BASE,build
from repeat import N,RUNS
from ranking import coords,tiles,ranks

# Keep P(detected) = .36 at :45 and .72 at :15, change dependence only.
# Each row equals P(no call logged through slot k), k from 0 to 6.
VERTICES=np.array([[1.,.64]+[.28]*i+[0.]*(5-i) for i in range(6)])


def verify():
    # Check feasibility using the 64 outcomes of six binary contacts.
    events=np.array(list(product([0,1],repeat=6)))
    A=np.vstack([np.ones(len(events)),events.T,np.cumprod(1-events,axis=1).T])
    for row in np.vstack([VERTICES,BASE]):
        b=np.r_[1.,np.tile([.36,.72],3),row[1:]]
        res=linprog(np.zeros(64),A_eq=A,b_eq=b,bounds=(0,None))
        assert res.success and np.max(abs(A@res.x-b))<1e-8
    # If contacts are fixed-rate, independent of location, every solution
    # has 0.28 >= p_2 >= ... >= p_6 >= 0, so these vertices are sufficient.
    a=-np.diff(np.r_[.28,BASE[2:],0.])/.28
    assert np.all(a>=0) and np.allclose(a@VERTICES,BASE)
    print('feasible joint laws checked. Independent weights on six vertices',a.round(5))


def report(q,title):
    q=q/q.sum(1,keepdims=True)
    ratio=q/q.max(1,keepdims=True)
    score=ratio.min(0)
    top=np.argsort(-score)
    ref=tiles(np.array([[85,-15],[-45,-15],[5,15],[5,25],[75,-25]]))
    print(title,'maximin ratio at',coords(top[0]),'next two',coords(top[1:3]).tolist())
    print('s,b,worst ratio, min/max %, max rank at a vertex, rank upper bound over all mixtures')
    for j in dict.fromkeys(np.r_[top[:3],ref]):
        possible=np.any(q>q[:,j,None]+1.e-14,axis=0)
        print(*coords(j),np.round(score[j],4),round(100*q[:,j].min(),4),
              round(100*q[:,j].max(),4),int(np.max((q>q[:,j,None]).sum(1)))+1,int(possible.sum()+1))
    print('best vertices',coords(q.argmax(1)).tolist())


def analyze(count):
    path=RUNS/f'aggregate{count}.npz'
    s=np.load(path)['stats'] if path.exists() else build(count)
    verify()
    a=s.sum((0,3,4))
    b=(s[:,:,:,0]+.1*s[:,:,:,1]).sum((0,3))
    for label,y in [('before chart',a),('after chart',b)]:
        z=VERTICES@y
        print(label,'early % by vertex',(100*z[:,1]/z.sum(1)).round(3))
    q=s.sum(2)
    for pd in [.9,0.,1.]:
        f=q[:,:,0]+(1.-pd)*q[:,:,1]
        m=VERTICES@f.sum(0)
        report(m,'fixed navigation mixture, detection '+str(pd))
        if pd==.9:
            report(np.einsum('vk,nkt->nvt',VERTICES,f).reshape(24,-1),'variable navigation mixture')
    chart=np.vstack([VERTICES@q[:,:,0].sum(0),VERTICES@q.sum(2).sum(0)])
    report(chart,'all detection between zero and one')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--count',type=int,default=N)
    analyze(p.parse_args().count)
