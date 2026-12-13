"""Test how far one would have to extend a close-pass penalty to change rank."""
import numpy as np
from passes import RUN,TILES,DIST,CHOICES
import argparse


def read(n):
    vals=[]
    for i in range(n):
        with np.load(RUN/f'{i}.npz') as f:
            names=f['names'].tolist()
            vals.append(f['values'])
    z=np.stack(vals)
    keys=['all',*TILES]
    assert np.allclose(z[:,:,0,:,0],1)
    assert np.all(np.diff(z[...,1:6],axis=-1)>=-1.e-10)
    assert np.all(z[...,1:6]>=z[...,11:16]-1.e-10)
    assert np.all(z[...,1:6]<=z[...,6:11]+z[...,11:16]+1.e-10)
    return names,keys,z


def report(names,keys,z):
    for j,name in enumerate(names):
        a=z[:,j].mean(0)
        for m in (0,1):
            b=a[:,m]
            frac=100*b/b[:,0,None]
            if name.endswith('default') or name=='sym_local':
                for k,label in enumerate(keys):
                    u=frac[k]
                    print(name,'mode',m,label,'mass',round(b[k,0]*100,4),'either H B one_min B1930 B2030 by2013 by2030',
                          ' '.join(f'{x:.3f}' for x in u[[*range(1,21),27,28,29,32,33,34,36,37]]))
            f=b[1:4,0,None]-b[1:4,1:6]
            if m==0:
                print('ranks',name,'G E S',' '.join(f'{v:.3f}' for v in b[1:4,0]*100),
                      'orders at r=1,3,5,10,15',''.join(np.array(list('GES'))[f.argmax(0)]),
                      'S minus G after 10 and 15',np.round(100*(f[2,-2:]-f[0,-2:]),3))
            if name.endswith('default'):
                print('survive',name,m,'G E S',np.round(100*f,4).tolist())
                margins=z[:,j,3,m,0,None]-z[:,j,3,m,1:6]-z[:,j,1,m,0,None]+z[:,j,1,m,1:6]
                print('S beats G by seed',np.sum(margins>0,axis=0))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--count',type=int,default=12)
    report(*read(p.parse_args().count))
