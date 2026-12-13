"""Compare R284’s gridded block totals with unrounded endpoint totals."""
import argparse,csv
import numpy as np
from scipy.ndimage import label
from PIL import Image
from olive_core import U337,U067,BAKER_XY
from repeat import src,FIRST,RUNS,N

ROT=np.stack([U337,U067])
# All block indices are in s,b coordinates in multiples of 10 NM.
M=96
SIZE=(2*M)**2


class Chart:
    def __init__(self):
        # Re-estimate the R244 Howland and Baker reference marks as in
        # Olive's chart_mask. Use a single complex number for the transform.
        a=np.asarray(Image.open(src('chart.jpg')).convert('RGB'),float)
        y,x=np.indices(a.shape[:2])
        r,g,b=np.moveaxis(a,-1,0)
        h=(g>r+25)&(g>b+25)&(x>520)&(x<590)&(y>430)&(y<490)
        self.origin=complex(x[h].mean(),y[h].mean())
        m=(x>=583)&(x<600)&(y>=630)&(y<645)
        baker=np.average(x[m]+1j*y[m],weights=(a[m].mean(1)-100).clip(0))
        self.mult=(baker-self.origin)/(BAKER_XY[0]-1j*BAKER_XY[1])
        comp,_=label((np.ptp(a,axis=2)<20)&(a.mean(2)>45))
        self.gray=comp==1+np.bincount(comp.flatten())[1:].argmax()
        print('Chart origin',np.round(self.origin,3),'scale',round(abs(self.mult),4),
              'cw degrees',round(np.angle(self.mult,deg=True),4))
        self.cover=np.zeros((280,180))
        y,x=np.mgrid[-259:300:2,-179:180:2]
        for u in np.arange(-2,3)*.4:
            for v in np.arange(-2,3)*.4:
                self.cover+=self.mask(x+u,y+v)/25

    def mask(self,x,y):
        p=self.origin+(x-1j*y)*self.mult
        u=np.rint(p.real).astype(int)
        v=np.rint(p.imag).astype(int)
        ok=(u>=0)&(u<self.gray.shape[1])&(v>=0)&(v<self.gray.shape[0])
        t=np.zeros_like(ok)
        t[ok]=self.gray[v[ok],u[ok]]
        return t

    def cells(self,x,y):
        col=np.floor((x+180)/2).astype(int)
        row=np.floor((y+260)/2).astype(int)
        inside=(col>=0)&(row>=0)&(row<280)&(col<180)
        cov=self.cover[row.clip(0,279),col.clip(0,179)]
        return col*2-179,row*2-259,inside,cov


def tiles(sb):
    ij=np.floor(sb/10).astype(int)+M
    assert ij.min()>=0 and ij.max()<2*M
    return ij[:,0]*2*M+ij[:,1]


def coords(t):
    a,b=np.divmod(t,2*M)
    return (np.stack([a,b],axis=-1)-M)*10+5


def ranks(values):
    return np.argsort(np.argsort(-values,axis=-1),axis=-1)+1


def report(n):
    chart=Chart()
    rows=list(csv.DictReader(src('where_consolidated.csv').open()))
    sb=np.array([[float(r[k])+5 for k in ('along_from','across_from')] for r in rows])
    idx=tiles(sb)
    published=np.array([float(r['share']) for r in rows])
    stats=[]; raw=[]
    for seed in range(FIRST,FIRST+n):
        x,y,w,t,k,b,nav=np.load(RUNS/f'{seed}.npy').T
        # Only six slots. Odd-numbered slots occur at :45, even ones at :15.
        z=w*.64**np.ceil(k/2)*.28**np.floor(k/2)
        u,v,inside,cov=chart.cells(x,y)
        exact=chart.mask(x,y)
        j=tiles(np.c_[x,y]@ROT.T)
        jc=tiles(np.c_[u,v]@ROT.T)
        if seed==FIRST:
            print('Original before 21:15',z[t<21.25].sum()/z.sum(),
                  'assigned sonar hit',.9*np.average(cov[inside],weights=z[inside]))
        def sum_by(key,val):
            return np.bincount(key,weights=val,minlength=SIZE)
        raw.append([sum_by(jc,z*inside*(1-.9*cov)),
                    sum_by(j,z*inside*(1-.9*cov)),
                    sum_by(j,z*(1-.9*exact))])
        stats.append([len(z),z.sum(),z@z])
    raw=np.array(raw)
    m=raw/raw.sum(2,keepdims=True)
    if not np.array_equal(np.round(m[0,0,idx],4),published):
        print(np.c_[published,m[0,0,idx]][:10])
        raise ValueError('original ranking does not match')
    print('All 40 original weights match their published precision.')
    print(n,'runs, draws',240000*n,'positive pre-silence weights',int(np.sum(stats,axis=0)[0]))
    print('Single-seed effective sizes before chart, min/max',
          np.round(np.percentile(np.array(stats)[:,1]**2/np.array(stats)[:,2],[0,100])))
    for i,kind in enumerate(('pixel','direct tile / pixel chart','direct tile and chart')):
        q=m[:,i,:]
        avg=raw[:,i].sum(0)/raw[:,i].sum()
        order=np.argsort(-avg)
        rr=ranks(q)
        print(kind,'first seed max',coords(q[0].argmax()),round(100*q[0].max(),4))
        print('top40 original mass',round(100*avg[idx].sum(),3),'ordered best40',round(100*avg[order[:40]].sum(),3))
        print('pooled s b %   SD pp   rank10 50 90   #first  #top20')
        show=np.unique(np.r_[order[:6],idx[[0,1,2,4,9]]])
        for j in show[np.argsort(-avg[show])]:
            print(*coords(j),round(100*avg[j],4),round(100*q[:,j].std(),4),
                  *np.percentile(rr[:,j],[10,50,90]).round(1),(rr[:,j]==1).sum(),(rr[:,j]<=20).sum())
        diff=(q[:,idx[0]]-q[:,idx[1]])*100
        print('first eastern minus A, pp',np.round([diff.mean(),diff.std(),diff.std()/np.sqrt(n)],4),
              'E ahead',np.sum(diff>0),'unique winners',len(np.unique(q.argmax(1))))
        top=np.argsort(-q,axis=1)[:,:20]
        print('overlap with published top 20, seeds after first',
              np.percentile(np.isin(top[1:],idx[:20]).sum(1),[0,50,100]) if n>1 else '-')
    np.savez_compressed(RUNS/f'rankings{n}.npz',raw=raw,reference=idx)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--count',type=int,default=N)
    report(p.parse_args().count)
