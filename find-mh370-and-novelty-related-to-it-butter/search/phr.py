"""Audit printed GA Pléiades object tables against independent labelled marker readings."""
from .download import get
from .terrain_grid import R,D
from grid import local,GEOD
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from PIL import Image
from io import BytesIO
from functools import lru_cache
import pymupdf
import re
URL='https://d28rz98at9flks.cloudfront.net/111041/Rec2017_013.pdf'
SHA='1812498a5735463293cc125a3b7d964d823d2d581100af337d8650e1254220bd'
def doc():return pymupdf.open(get('phr.pdf',URL,limit=35000000,sha=SHA))
def objects():
    # Parse one printed line per value. On split tables, ignore page footers.
    rows=[]
    with doc() as pdf:
        for page in (14,15,16,17,18,19,20):
            text=[s.strip()for s in pdf[page-1].get_text().splitlines() if s.strip()]
            scene={14:1,15:1,16:2,17:3,18:3,19:4,20:4}[page]
            for j,item in enumerate(text):
                if not re.fullmatch(r'-?\d+\.\d+',item) or j<1 or j+4>=len(text):continue
                if not re.fullmatch(r'[0-9]{1,2}\^?',text[j-1]):continue
                if not re.fullmatch(r'-?\d+\.\d+',text[j+1]):continue
                k=int(text[j-1].rstrip('^'));lat,lon=map(float,text[j:j+2])
                px,area,kind=map(int,text[j+2:j+5])
                if (scene,k)==(2,12):
                    assert lat==91.29775 and lon==-35.275048
                    lat,lon=lon,lat
                assert 90<lon<92 and -36<lat<-34 and 0<kind<=5
                rows.append((scene,k,lat,lon,px,area,kind))
    df=pd.DataFrame(rows,columns='scene point lat lon pixels stated_m2 grade'.split())
    assert np.array_equal(df.groupby('scene').size(),[11,12,11,36]),df.groupby('scene').size()
    return df
@lru_cache
def img(scene):
    with doc() as pdf:
        page=[11,14,15,17,18][scene]
        d=pdf.extract_image(pdf[page-1].get_images()[int(scene==0)][0])
        return np.array(Image.open(BytesIO(d['image'])).convert('RGB'))
# Manual readings in pixel coordinates of the embedded browse figures 5–8.
# Values from obscured markers are omitted, without moving points around to fit.
OBS={
1:{1:(246,178),2:(235,264),3:(248,211),4:(264,211),5:(310,59),6:(332,181),7:(412,245),8:(404,400),9:(486,240),10:(502,247),11:(334,168)},
2:{1:(609,186),2:(645,210),3:(305,382),4:(273,671),5:(113,358),6:(109,334),7:(173,68),8:(156,769),9:(148,764),10:(291,478),11:(198,109),12:(229,411)},
3:{1:(386,7),2:(67,72),3:(493,270),4:(521,268),5:(465,55),6:(476,388),7:(233,538),8:(599,489),9:(525,625),10:(376,680),11:(357,694)},
4:{1:(44,12),6:(507,190),7:(429,165),8:(505,216),12:(73,289),13:(82,292),14:(126,284),15:(223,277),16:(256,279),17:(275,347),19:(284,361),20:(255,401),21:(244,450),22:(216,454),28:(197,518),29:(358,565),30:(120,564),31:(151,647),32:(549,605),33:(687,726),34:(658,739),35:(653,745),36:(154,701)}}
def fit(scene,tab):
    p=tab[tab.scene==scene].copy()
    design=np.c_[p.lon.values-91,p.lat.values+35,np.ones(len(p))]
    markers=OBS[scene]
    q=p.point.isin(markers)
    obs=np.array([markers.get(k,(np.nan,np.nan))for k in p.point])
    def calc(use):return np.linalg.lstsq(design[use],obs[use],rcond=None)[0]
    matrix=calc(q)
    pred=design@matrix
    p[['measured_x','measured_y']]=obs;p[['calc_x','calc_y']]=pred
    p['res_px']=np.linalg.norm(obs-pred,axis=1)
    p['loo_px']=[np.linalg.norm(obs[i]-design[i]@calc(q&(p.point!=k))) for i,k in enumerate(p.point)]
    return p,matrix
if __name__=='__main__':
    t=objects()
    print(t.groupby(['scene','grade']).size().unstack())
    for k in range(1,5):
        a,m=fit(k,t)
        print(k,'transform',np.round(m[:2],1).tolist(),'error, median max',round(a.loo_px.median(),1),round(a.loo_px.max(),1))
        print(a.loc[a.loo_px>4,['point','measured_x','measured_y','calc_x','calc_y','loo_px']].round(1).head(8).to_string(index=False))
