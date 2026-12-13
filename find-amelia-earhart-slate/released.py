"""Read post-chart weighted release points at their individual end times."""
from pathlib import Path
import numpy as np
from repeat import RUNS,FIRST
from dependence import BASE
from ranking import Chart,ROT


def flights(kind,count):
    if kind=='olive':
        chart=Chart()
        for seed in range(FIRST,FIRST+count):
            x,y,w,t,k,b,nav=np.load(RUNS/f'{seed}.npy').T
            sb=np.c_[x,y]@ROT.T
            yield sb,t-20-13/60,w*BASE[k.astype(int)]*(1-.9*chart.mask(x,y))
    else:
        for j in range(count):
            with np.load(Path('sources/paired')/f'{kind}_{73409+100*j}.npz') as f:
                a=f['positive']; mask=f['mask']
            x,y,g,group,far,w,sym,slots=a.T
            yield a[:,:2],g/60,w*BASE[slots.astype(int)]*(1-.9*mask)
