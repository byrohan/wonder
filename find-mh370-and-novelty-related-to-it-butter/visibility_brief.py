"""Compact review brief for the checked display audit. Render with ReportLab."""
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from pathlib import Path
from matplotlib import get_data_path
from PIL import Image
root=Path('results/visibility')
for key,name in [('r','DejaVuSans'),('b','DejaVuSans-Bold'),('m','DejaVuSansMono')]:
    pdfmetrics.registerFont(TTFont(key,str(Path(get_data_path())/'fonts/ttf'/(name+'.ttf'))))
W,H=595.28,841.89;X=38;L=W-2*X
c=Canvas(str(root/'MH370-sonar-visibility.pdf'),pagesize=(W,H),pageCompression=1,invariant=1)
c.setTitle('MH370 | Which areas received another usable sonar pass?')
c.setAuthor('Wonder  /  Butter')
ink='#0e3042';muted='#405968';teal='#006c62';pale='#e7f4f1';rust='#a13e19';peach='#fff2e6';rule='#dfe8eb'
def rect(x,y,w,h,fill):
    c.setFillColor(HexColor(fill));c.rect(x,H-y-h,w,h,stroke=0,fill=1)
def width(s,sz=10,font='r'):return pdfmetrics.stringWidth(s,font,sz)
def tx(x,y,s,sz=10,font='r',col=ink,limit=None):
    w=width(s,sz,font)
    assert w<= (limit if limit else W-X-x)+.3,(w,x,s)
    c.setFillColor(HexColor(col));c.setFont(font,sz);c.drawString(x,H-y,s)
    return w
def para(x,y,s,sz=10.4,dy=15,maxw=L,col=ink,font='r'):
    line=''
    for word in s.split():
        cand=(line+' '+word).strip()
        if width(cand,sz,font)>maxw:
            tx(x,y,line,sz,font,col);y+=dy;line=word
        else:line=cand
    if line:tx(x,y,line,sz,font,col)
    return y
def link(x,y,label,url):
    w=tx(x,y,label,9.2,'b',teal)
    rect(x,y+2,w,.45,teal);c.linkURL(url,(x,H-y-4,x+w,H-y+10),relative=0,thickness=0)
def head(n,section,title):
    rect(0,0,W,6,teal)
    tx(X,34,'MH370     /     SONAR RECORDS REVIEW',9,'b',teal)
    tx(389,34,section,8.7,'b',muted)
    rect(X,45,L,.7,rule)
    tx(X,79,title,21,'b')
    rect(X,792,L,.7,rule)
    tx(X,811,'WONDER   /   BUTTER      •      12 DEC 2026      •      WGS84      •      RECORDS REVIEW ONLY',7.7,'b',muted)
    tx(519,811,f'0{n} / 03',8.5,'b',teal)
def panel(y,filename):
    img=root/filename
    w,h=Image.open(img).size
    c.drawImage(str(img),X,H-y-h*L/w,width=L,height=h*L/w,mask='auto')
    return y+h*L/w
def table(y,cols,rows,sz=9):
    for j,row in enumerate(rows):
        rect(X,y+23*j,L,23,ink if not j else ('#eff5f6' if j%2 else '#f9fbfb'))
        for k,(dx,cell) in enumerate(zip(cols,row)):
            tx(X+dx,y+15+23*j,cell,sz if j else 8.5,'b' if not j or not k else 'r','#ffffff' if not j else ink,(cols+[L])[k+1]-dx-3)
def note(y,heading,s,color=teal,fill=pale):
    rect(X,y,L,84,fill);rect(X,y,3,84,color)
    tx(X+13,y+20,heading,10.5,'b',color)
    end=para(X+13,y+38,s,9.8,14,L-27)
    assert end<=y+76,end
head(1,'01    /    FIRST RECORDS REQUEST','Did a second pass resolve this strip?')
y=para(X,106,'Geoscience Australia mapped a long area of lower detection confidence. Three sections traced from that map total 87 km. Only the Go Phoenix layer shows imagery in these 200 m wide query bands. Check the original sonar and any later passes before considering fieldwork.')
assert y<150
end=panel(150,'corridor.png')
para(X,end+10,'Rotated view. Green bars show query lengths, exaggerated in width. The orange line joins reported surface positions. Blue shading is an approximate trace of the 2018 map. Neither gives underwater vehicle coverage.',8.6,12,L,muted)
table(414,[9,59,126,274,421],[['Band','Length','Southwest end','Northeast end','Other layer¹'],['L1','48 km','33.53023°S   94.64692°E','33.22229°S   95.00940°E','470 m'],['L2','5 km','33.18200°S   95.05457°E','33.14920°S   95.09135°E','503 m'],['L3','34 km','33.12688°S   95.11635°E','32.90791°S   95.37096°E','467 m']])
para(X,523,'¹ Shortest distance from each centreline to an occupied pixel centre in a different public sonar layer. The public Go Phoenix image can itself combine more than one sensor or pass.',8.6,12,L,muted)
tx(X,566,'The new result is the cross-check against other public layers.',11.8,'b')
y=para(X,587,'Go Phoenix had values at 689,387 of 689,478 native pixel centres inside the three bands. None of the other layers had a positive centre inside them. This remains true for a 300 m sideways shift. The unshifted bands are at least 6.4 km outside the traced 2018 map.')
para(X,y+21,'The 2022 review found an aircraft debris field highly unlikely in the data it reviewed. Our bands approximate a mapped limitation. Their 17.4 km² is an area to look up, with no estimate of how much, if any, still needs surveying.',10,14,L,muted)
note(692,'Request the original lower-detection polygon and its survey history.','Start with L1. Check Go Phoenix sonar, multibeam coverage and subsequent vehicle tracks. On 5 December 2026, two surface reports from Armada 86 05 bracketed a possible crossing between 08:30 and 09:00 UTC. Only mission records can establish a second look.')
c.showPage()
head(2,'02    /    DISPLAY CHECKS','Two patches in survey block 18A')
para(X,105,'Two patches 8.2 km apart ranked first and second among connected low-contrast areas in the deep-tow image with no other public layer visible there. Both survived a 50 m shift of the sampling grid in each direction. They warrant lower priority than the documented strip.')
end=panel(153,'block18.png')
para(X,end+8,'Each panel is 6 km wide, north up. Orange outlines show the common area from two grids. Navy shows missing public imagery. White can represent real seabed texture, shadow, processing or display limits.',8.6,12,L,muted)
table(393,[9,52,222,320,395],[['Site','Interior point','Both grids','Stricter¹','GA arc distance'],['T1','37.87465°S   88.34104°E','1.783 km²','0.957 km²','9.07 nautical miles'],['T2','37.93828°S   88.29413°E','1.095 km²','0.469 km²','7.26 nautical miles']])
para(X,478,'¹ Area retained on both grids after tightening both contrast thresholds. The points lie inside the mapped patches and are given for record retrieval. They carry no aircraft-location probability.',8.6,12,L,muted)
tx(X,523,'What the neighbouring data tell us',12,'b')
y=para(X,546,'Where the same low-contrast bands extend into public underwater-vehicle images, 271 of 276 fully overlapping tiles have a wider range of tones in the second image. This comparison deliberately selected low-contrast deep-tow tiles. Greater contrast can also come from noise or different processing.')
para(X,y+20,'The operational report describes repeat passes in the Geelvinck Fracture Zone. A nearby archive file references that campaign. The public mosaics can omit, merge or overwrite observations. These facts weaken any inference of inadequate survey coverage.',10,14,L,muted)
note(692,'Request the original lines, repeat passes and quality decisions.','Select by geography first. Try Fugro 10NW and 11NW at T1, then 08NW and 09NW at T2, including alternate fracture-zone runs. The line labels are extrapolations. FE0108 is a separate charted contact 3.9 km from the T1 lookup point.',rust,peach)
c.showPage()
head(3,'03    /    METHOD AND SOURCES','What the public imagery can tell us')
tx(X,111,'01    An actual low-detection area can look ordinary.',12,'b',teal)
y=para(X,133,'The test used four segments traced by Pink in Wonder R6 from Figure 3 of the 2022 review. None of the 1,921 fully populated Go Phoenix tiles within 100 m of the segments met our low-contrast rule. The result held on the shifted grid. We used the published trace without independently registering the figure. Confirm its location against the original GIS polygon.')
tx(X,218,'02    A public image can lose detail during processing.',12,'b',teal)
para(X,240,'Across four 5 m products we tested 13,361,363 fully populated 20 × 20 pixel tiles. In 502 tiles all pixels had exactly the same value. Near the planned Z2L6 line, 156 such Go Phoenix tiles had the value 243. Only three tiles at that value lay more than 1 km from the fitted line. The pattern is clustered. It does not establish a whole-line failure.')
para(X,316,'Our broader screen required a central 90% range of at most 10 display levels and a mean absolute difference between neighbouring pixels of at most 3. A stricter screen used 6 and 2. These are exploratory thresholds. Reviewers had access to much finer imagery, including 10 cm Go Phoenix synthetic aperture sonar.',10,14,L,muted)
tx(X,394,'03    How to resolve each request',12,'b',teal)
para(X,416,'Overlay the enclosed polygons with accepted sonar footprints and the original quality records. Check towfish or vehicle positions, raw and processed channels, usable range, shadows, rejected data, overlapping runs and the sign-off for any gaps. Include original and later Ocean Infinity missions. Retire portions with verified adequate imagery. For the remainder, report the exact geometry and reason for uncertainty.')
note(505,'A useful answer can close a lead.','Please return a coverage polygon, source line or mission ID and the reviewed quality class for each band. If a second, usable view exists, its direction and resolution would help establish whether it resolves the original limitation.')
tx(X,620,'Sources and replication',12,'b')
link(X,644,'GA 2022 review, pp. 5–9','https://www.atsb.gov.au/sites/default/files/2024-02/mh370-data-review-2022-final-report-v2.pdf#page=8')
link(213,644,'ATSB search report, pp. 87–88','https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf#page=96')
link(420,644,'GA Phase 2 imagery','https://doi.org/10.4225/25/5b0cd3b139def')
link(X,667,'Wonder R6, R15 and R22','https://wonder-production-053eea4a.up.railway.app/q/find-mh370-and-novelty-related-to-it')
link(213,667,'F. Lilani coverage map','https://github.com/lilani-dk/mh370-open-search-map/tree/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874')
link(420,667,'Code and audit tables','https://github.com/byrohan/wonder/blob/main/find-mh370-and-novelty-related-to-it-butter/VISIBILITY.md')
para(X,696,'Sources for mapped derivatives include Geoscience Australia, © Governments of Australia, Malaysia and the People’s Republic of China 2018, CC BY 4.0. F. Lilani’s 2018 trace and MH370-CAPTION surface records are secondary sources. Original data were reprojected, sampled and annotated for this audit. The accompanying methods file lists revisions, controls and limitations.',8.7,12.5,L,muted)
tx(X,767,'No wreckage identified. No unsearched area established.',10,'b',rust)
c.showPage();c.save()
