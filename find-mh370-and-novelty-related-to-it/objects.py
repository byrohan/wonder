"""Transcribe GA Record 2017/13 Tables 1–4 deterministically from public PDF text."""
import re
import numpy as np
from sources import retrieve

URL="https://d28rz98at9flks.cloudfront.net/111041/Rec2017_013.pdf"
SHA="1812498a5735463293cc125a3b7d964d823d2d581100af337d8650e1254220bd"

def objects():
    import pymupdf
    # Page numbers here include the title page.
    pages={1:[14,15],2:[16],3:[17,18],4:[19,20]}
    rows=[]
    row_pat=r'(?<!\S)(\d{1,2})\^?\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(\d+)\s+(\d+)\s+([1-5])(?=\s|$)'
    with pymupdf.open(retrieve(URL,'phr.pdf',SHA)) as pdf:
        for scene,indices in pages.items():
            for page in indices:
                for m in re.finditer(row_pat,pdf[page-1].get_text()):
                    oid,lat,lon,pixels,area,kind=map(float,m.groups())
                    if (scene,oid)==(2,12):
                        # Table 2 prints 91.29775 in the latitude column. Only
                        # the swapped assignment is geographically admissible.
                        assert (lat,lon)==(91.29775,-35.275048)
                        lat,lon=lon,lat
                    assert -36<lat<-34 and 90<lon<92
                    rows.append((scene,int(oid),lon,lat,int(kind),int(pixels),int(area)))
    a=np.array(rows,dtype=[("scene","i4"),("point","i4"),("lon","f8"),("lat","f8"),
                           ("kind","i4"),("pixels","i4"),("area","i4")])
    for i,n in enumerate((11,12,11,36),1):
        assert np.array_equal(a['point'][a['scene']==i],np.arange(1,n+1))
    assert (a["kind"]==5).sum()==12
    return a

if __name__=="__main__":
    a=objects()
    for i in range(1,5):
        print("Scene",i,"counts for origin classes 1 to 5",np.bincount(a['kind'][a['scene']==i],minlength=6)[1:])
