"""Conservative 64 by 64 native-cell occupancy index for the 5 m AUV visualisation."""
from grid import ROOT,open_all,np
def build():
    ds=open_all()['auv']
    step=64
    occ=np.zeros(((ds.height+step-1)//step,(ds.width+step-1)//step),bool)
    for i in range(0,ds.height,1024):
        a=ds.read(1,window=((i,min(i+1024,ds.height)),(0,ds.width)))
        h,w=a.shape
        pad=np.zeros((1024,occ.shape[1]*step),bool)
        pad[:h,:w]=(a>0)&(a<=255)
        tile=pad.reshape(16,step,-1,step).any(axis=(1,3))
        dest=occ[i//step:i//step+16]
        dest[:]=tile[:len(dest)]
        if i%16384==0:print(i,occ.sum(),flush=True)
    y,x=np.nonzero(occ)
    v=np.c_[*(ds.transform*((x+.5)*step,(y+.5)*step))]
    print(len(v))
    np.save(ROOT/'occupied.npy',v)
if __name__=='__main__':build()
