"""Which named Go Phoenix line is closest to the separately derived R10 strip?

Register eight public GP contact maps using their own graticules. Locate red
planned lines by their chart labels. No R4 or R9 locations enter the fits.
"""
import numpy as np
import pymupdf
from contact_reports import report,panel
from check_flat import metric,HOLE,axis
from check_footprints import POINTS
from geo import write_csv

# Chart page: western gridline (degrees,minutes E), northern line (degrees,minutes S),
# observed intersection pixels (upper row W to E then lower row), approximate
# x+y of red Z2L6 from the label, contact (lon, lat) on prior page.
CHARTS={
 52:((92,55),(35,7),[(209,154),(448,154),(687,154),(209,445),(448,445),(688,445)],865,(92.93000,-35.12500)),
 54:((93,50),(34,21),[(144,125),(386,127),(627,130),(142,417),(383,419),(625,421)],1043,(93.85118,-34.35992)),
 56:((93,59),(34,14),[(219,173),(461,175),(702,178),(216,464),(457,467),(699,469)],1023,(93.99604,-34.24052)),
 58:((94,5),(34,8),[(105,18),(347,21),(589,23),(102,309),(344,312),(586,315)],1040,(94.10382,-34.14930)),
 60:((95,13),(33,11),[(205,19),(450,24),(695,29),(199,309),(444,315),(689,319)],899,(95.23034,-33.19913)),
 62:((95,34),(32,54),[(85,109),(331,115),(576,121),(79,400),(324,406),(569,411)],517,(95.58832,-32.91054)),
 64:((95,30),(32,57),[(179,225),(424,231),(670,237),(173,516),(418,522),(663,528)],869,(95.51520,-32.95403)),
 66:((94,14),(34,1),[(86,41),(328,44),(571,47),(83,332),(325,335),(567,339)],887,(94.25517,-34.03129)),
}
def grid(k):
    x,y,pixels,_,_=CHARTS[k]
    points=[(x[0]+(x[1]+c)/60,-y[0]-(y[1]+r)/60) for r in range(2) for c in range(3)]
    return np.column_stack([pixels,np.ones(6)]),metric(points)

def register(k,omit=-1):
    a,b=grid(k)
    select=np.arange(6)!=omit
    affine=np.linalg.lstsq(a[select],b[select],rcond=None)[0]
    return affine,np.linalg.norm(a@affine-b,axis=1)

def red(image,k,line,contrast=30):
    # Each transcribed x+y band follows a different label in each diagram.
    # The neighboring even-numbered lines are ~357 pixels apart in x+y.
    intercept=CHARTS[k][3]+(line-6)*178.5
    r,g,b=image.transpose(2,0,1)
    y,x=np.nonzero((r>np.maximum(g,b)+contrast)&(g<100)&(b<100))
    keep=abs(x+y-intercept)<12
    if keep.sum()<60:
        return None
    pts=np.column_stack((x[keep],y[keep],np.ones(keep.sum())))
    return pts

def rotation(v):
    v=v/np.linalg.norm(v)
    if v[0]<0:
        v=-v
    return np.column_stack([v,[v[1],-v[0]]])

def fit(points):
    # Orthogonal least squares with one vote per panel, not per red pixel.
    center=points.mean(axis=0)
    u=np.linalg.svd(points-center,full_matrices=False)[2][0]
    return center,rotation(u)

def compare(points,case):
    c,A=fit(points)
    start,d=axis()
    residuals=(points-c)@A
    north=(metric([HOLE])[0]-c)@A
    checks=(metric(POINTS)-c)@A
    origin=(start-c)@A
    return dict(case=case,panels=len(points),span_km=round(float(np.ptp(residuals[:,0])/1e3),3),
        bearing=round(float(np.degrees(np.arctan2(*A[:,0]))),6),
        rms_m=round(float(np.sqrt(np.mean(residuals[:,1]**2))),2),
        worst_m=round(float(np.max(abs(residuals[:,1]))),2),
        at_axis_origin_m=round(float(origin[1]),2),north_m=round(float(north[1]),2),
        max_rectangle_m=round(float(np.max(abs(checks[:,1]))),2))

def main():
    rows=[]
    fits=[]
    with pymupdf.open(report()) as pdf:
        images={k:panel(pdf,k) for k in CHARTS}
    for line in (4,6,8):
        points=[]
        pages=[]
        for k,image in images.items():
            tr,err=register(k)
            px=red(image,k,line)
            if px is None:
                continue
            mark=np.array([400.,300.,1.])@tr
            center_error=np.linalg.norm(mark-metric([CHARTS[k][4]])[0])
            post=px.mean(axis=0)@tr
            start,d=axis()
            along,across=(post-start)@rotation(d)
            rows.append(dict(page=k,contact=f'GP-{k//2-2:03}',line=f'Z2L{line}',
                    grid_rms_m=round(float(np.sqrt(np.mean(err**2))),2),
                    contact_error_m=round(float(center_error),2),samples=len(px),
                    east_m=round(post[0],2),north_m=round(post[1],2),
                    along_m=round(along,2),across_m=round(across,2)))
            pages.append(k)
            points.append(post)
        points=np.array(points)
        fits.append(compare(points,'Z2L'+str(line)))
        print(fits[-1])
        if line!=6:
            continue
        assert pages==list(CHARTS)
        for i,k in enumerate(pages):
            fits.append(compare(np.delete(points,i,axis=0),'omit_'+str(k)))
        for subset,label in [(pages[-3:],'GP029_031'),(pages[:5],'GP024_028'),
                             (pages[1:],'without_end'),([58,66,60],'local_bracket')]:
            fits.append(compare(points[[pages.index(k) for k in subset]],label))
        for omit in range(6):
            sample=np.array([red(img,k,6).mean(axis=0)@register(k,omit)[0] for k,img in images.items()])
            fits.append(compare(sample,'grid_omit_'+str(omit)))
        for limit in [20,45]:
            sample=np.array([red(img,k,6,limit).mean(axis=0)@register(k)[0] for k,img in images.items()])
            fits.append(compare(sample,'contrast_'+str(limit)))
        c,A=fit(points)
        for r in rows:
            if r['line']=='Z2L6':
                p=metric([CHARTS[r['page']][4]])[0]
                print(r['page'],'grid',r['grid_rms_m'],'contact',r['contact_error_m'],
                      'vs R10',r['across_m'],'target offset',round(((p-c)@A)[1],1))
    write_csv('chart_points.csv',rows)
    write_csv('line_id.csv',fits)

if __name__=='__main__':
    main()
