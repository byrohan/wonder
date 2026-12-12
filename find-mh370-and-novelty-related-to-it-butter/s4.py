"""Compare the actual plotted curves in Al-Qattan et al. Fig S4 to the paired CSV."""
from zipfile import ZipFile
from io import BytesIO
from PIL import Image
from lepas import get, pack, tab, isotope
import numpy as np
COLORS={2410:(229,19,13),2632:(29,50,247),3003:(51,208,20),3306:(162,82,191),7228:(233,157,11)}
def traces(dx=0,dy=0):
    with ZipFile(get('Lepas supplemental Commons.docx')) as z:
        a=np.asarray(Image.open(BytesIO(z.read('word/media/image5.png'))).convert('RGB'))
    assert a.shape==(2070,3993,3)
    # The plot runs backwards, elapsed days 154 to 0 left to right.
    # Use exact stroke centres where visible. Remove upper left legend.
    out={}
    for k,v in COLORS.items():
        values=np.full(155,np.nan)
        for i in range(155):
            col=int(round(3754-3516*i/154+dx))
            block=a[300:1830,max(241,col-2):min(3753,col+3)]
            y,_=np.nonzero(np.all(block==v,axis=-1))
            y=y+300
            if col<1050:y=y[y>798]
            if len(y)>2 and np.ptp(y)<60:values[i]=28-(np.median(y)-298-dy)*9/1533
        out[k]=values
    return out
def check():
    data=pack('Feb25')
    for k,y in traces().items():
        m=np.isfinite(y)
        print(k,m.sum(),'curve',y[::20].round(2))
        for name,z in [('00',data[:,::2,2]),('mean',(data[:,:-1:2,2]+data[:,1::2,2])/2)]:
            n=z.shape[1]
            rmse=np.sqrt(np.mean((z[:,m[:n]]-y[:n][m[:n]])**2,axis=1))
            print(name,rmse[k-1].round(3),np.nanmin(rmse).round(4),np.nanargmin(rmse)+1,(rmse<rmse[k-1]).sum())
if __name__=='__main__':check()
