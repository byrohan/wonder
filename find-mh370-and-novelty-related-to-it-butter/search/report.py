"""Build the standalone public brief using published tables and charts only."""
from pathlib import Path
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from matplotlib import get_data_path
import pandas as pd,sys
from PIL import Image
R=Path('results/search')
D=Path('cache/search')
base=D if '--partial'in sys.argv else R
for k,n in [('r','DejaVuSans'),('b','DejaVuSans-Bold'),('m','DejaVuSansMono')]:
    pdfmetrics.registerFont(TTFont(k,str(Path(get_data_path())/'fonts/ttf'/(n+'.ttf'))))
W,H=595.28,841.89;X=36;L=W-X*2
ink='#0d3144';muted='#425f6c';teal='#006d63';pale='#e9f5f1';rust='#9a431b';peach='#fff3e6';rule='#d7e3e6'
c=Canvas(sys.argv[1],pagesize=(W,H),pageCompression=1,invariant=1)
c.setTitle('MH370 | Where a second sonar view could matter')
c.setAuthor('Wonder / Butter • Independent public-data study')
def rect(x,y,w,h,fill):
    c.setFillColor(HexColor(fill));c.rect(x,H-y-h,w,h,stroke=0,fill=1)
def width(s,sz=10,font='r'):return pdfmetrics.stringWidth(s,font,sz)
def tx(x,y,s,sz=10,font='r',col=ink,limit=None):
    w=width(s,sz,font)
    assert w<=(limit or W-X-x)+.3,(w,x,s)
    c.setFillColor(HexColor(col));c.setFont(font,sz);c.drawString(x,H-y,s)
    return w
def para(y,s,sz=10.5,dy=15,x=X,maxw=L,col=ink,font='r'):
    line=''
    for word in s.split():
        cand=(line+' '+word).strip()
        if width(cand,sz,font)>maxw:
            tx(x,y,line,sz,font,col);y+=dy;line=word
        else:line=cand
    if line:tx(x,y,line,sz,font,col)
    return y
def links(y,pairs):
    x=X
    for label,url in pairs:
        w=tx(x,y,label,8.8,'b',teal)
        rect(x,y+2,w,.45,teal);c.linkURL(url,(x,H-y-4,x+w,H-y+10),relative=0,thickness=0)
        x+=w+20
def head(n,section,title):
    rect(0,0,W,6,teal)
    tx(X,32,'MH370     /     SONAR RECORDS ATLAS',9,'b',teal)
    tx(W-X-width(section,8.7,'b'),32,section,8.7,'b',muted)
    rect(X,43,L,.65,rule)
    tx(X,77,title,20.5,'b')
    rect(X,790,L,.65,rule)
    tx(X,807,'WONDER  /  BUTTER      •      12 DEC 2026      •      WGS84      •      INDEPENDENT RECORDS REVIEW',7.6,'b',muted)
    tx(519,807,f'0{n} / 06',8.5,'b',teal)
def panel(y,file,scale=1.):
    img=(base if file=='ridge_view.png'else R)/file
    w,h=Image.open(img).size;sw=L*scale
    c.drawImage(str(img),X+(L-sw)/2,H-y-h*sw/w,width=sw,height=h*sw/w,mask='auto')
    return y+h*sw/w
def table(y,cols,rows,sz=9.2,dy=24):
    for j,row in enumerate(rows):
        rect(X,y+dy*j,L,dy,ink if not j else ('#edf4f5' if j%2 else '#f7fafa'))
        for k,(dx,cell) in enumerate(zip(cols,row)):
            tx(X+dx,y+4+dy*.5+dy*j,cell,sz if j else 8.7,'b' if not j or not k else 'r','#ffffff' if not j else ink,(cols+[L])[k+1]-dx-3)
    return y+dy*len(rows)
def note(y,heading,s,warning=False):
    color,fill=(rust,peach) if warning else (teal,pale)
    rect(X,y,L,79,fill);rect(X,y,3,79,color)
    tx(X+13,y+19,heading,10.6,'b',color)
    end=para(y+37,s,9.8,14,X+13,L-27)
    assert end<=y+72,(end,y)
    return y+79
def label(y,s):tx(X,y,s,12,'b',teal)
def small(y,s):return para(y,s,8.9,12,col=muted)
def foot(y,pairs,credit=True):
    if credit:
        assert y<=735,y
        small(754,'Sonar and terrain adapted from Geoscience Australia, governments of Australia, Malaysia and the People’s Republic of China, 2018, CC BY 4.0. Independent analysis. Locations are for records review only.')
    else:assert y<=762,y
    links(780,pairs)
    print('body ends',round(y));c.showPage()
URL='https://github.com/byrohan/wonder/blob/main/find-mh370-and-novelty-related-to-it-butter/'
GA='https://www.atsb.gov.au/sites/default/files/2024-02/mh370-data-review-2022-final-report-v2.pdf#page=8'
OPS='https://www.atsb.gov.au/sites/default/files/media/5773565/operational-search-for-mh370_final_3oct2017.pdf#page='
GP='https://mh370.radiantphysics.com/wp-content/uploads/2023/10/Contact-Investigation-Report-GP-merged.pdf#page='
head(1,'01    /    RECOMMENDATION','Where a second sonar view could matter')
y=para(105,'Start with Go Phoenix survey line Z2L13 near 33.0400°S, 95.2176°E. The key question is whether the original search or a later vehicle obtained a usable second view. For the strongest terrain lead, see the 17NW test on page 4. Neither site has yielded aircraft evidence.')
assert y<150
y=panel(154,'gp_query.png')
y=small(y+11,'Both panels are rotated along the survey. The top shows three earlier records windows in green and the first 9 km to check in orange. The lower panel shows this rectangle in yellow over the public Go Phoenix image.')
y=table(y+15,[9,157,335],[['Q13   /   WGS84','Latitude','Longitude'],['Southwest end','33.06896° S','95.18387° E'],['Northeast end','33.01102° S','95.25130° E'],['Width and area','200 m total width','1.80 km² approximately']],dy=23)
y=para(y+23,'Geoscience Australia’s 2022 review describes a 21.7 km² elongated area of lower detection confidence. Four sections traced by another Wonder participant follow the same planned line. Q13 is a smaller lookup window we selected from that tracing. The original boundaries remain unverified.',10.1,14)
y=note(y+16,'What would close the case?','Obtain the original quality polygon and all accepted sonar passes. Drop Q13 if the polygon lies elsewhere or another view resolves it. The 2022 review concluded an aircraft debris field was highly unlikely within its reviewed region.',True)
foot(y,[('2022 review, pp. 8–9',GA),('Survey chart, p. 48',GP+'48'),('Methods and sources',URL+'search/PHOENIX.md'),('Q13 polygon',URL+'results/search/gp_query.geojson')])
head(2,'02    /    LINE IDENTIFICATION','Why the line matters more than the box')
y=para(105,'Two charts put Z2L13 about 14.40 km and 14.38 km northwest of a fitted reference line. In 30 contact records with an unambiguous side and range, the regular pattern put all 30 on the correct side and 27 within 150 m. The largest discrepancy was 488 m.')
y=para(y+22,'All four traced segments lie 282–541 m southeast of Z2L13. The tracing comes from Pink’s Wonder result R6. Cobalt’s earlier work helped identify the survey grid. We checked the Go Phoenix charts independently. We could not independently align Figure 3 of the 2022 report.',10.1,14)
y=panel(y+15,'gp_stress.png')
y=small(y+11,'Assume 1,600 m line spacing. Change the horizontal reach on each side and the combined allowance for errors in the line and the trace. A 1,100 m reach or a 200 m allowance removes the 9 km selection.')
label(y+28,'How the 87 km became 9 km')
y=para(y+49,'Divide the earlier windows into kilometres. Across a 200 m wide strip plus 150 m of uncertainty, require only Z2L13 to reach it at 1 km range. Prefer a centreline at least 1.5 km from another public product and a box at least 5 km from later surface tracks. These are exploratory choices. The tightest edge has only about one metre to spare.',10.1,14)
y=para(y+20,'Every one of 71,163 Go Phoenix pixel centres in Q13 has a value. A single product can include repeat looks. Elsewhere, contact GP-044 appears on two lines even though no other public product is within 1.5 km. No return in Q13 has been identified as a contact.',10.1,14)
y=note(y+16,'Records to retrieve','Start with Z2L13, Z2L11 and Z2L15, original imagery, multibeam coverage, quality flags and infill. Include complete vehicle missions around 3 March 2018, 20–21 UTC and 5 December 2026, 06–06:30 UTC. A ship position alone cannot establish what a vehicle saw.')
y=small(y+18,'The closest tracked surface segments to Q13 in our snapshot are about 5.05 km for Seabed Constructor and 7.46 km for Armada 86 05. Records through 12 December 2026, 10 UTC. Both windows are starting points only.')
foot(y,[('GP-044, pp. 88–90',GP+'88'),('ATSB coverage definitions',OPS+'96'),('Sensitivity table',URL+'results/search/gp_stress.csv'),('Track sources',URL+'TRIPS.md')],False)
head(3,'03    /    TERRAIN TEST','A ridge can hide a patch of seabed')
y=para(105,'At 33.64943°S, 94.38711°E, the planned line puts a ridge between the sonar and the test point. At 34.52765°S, 93.81713°E, steep terrain also looked promising until the planned line put the sonar on the clear side.')
y=panel(y+15,'profiles.png')
y=small(y+10,'The orange ray runs from a simulated vehicle 150 m above the bottom to a point 1 m above the bed. The left ridge rises about 52 m above that ray. The right ray clears the bed. Axes have different vertical scales.')
def item(key,case,col='full_pct'):
    z=measure.loc[(key,case),col]
    return '0' if z==0 else ('<0.01%' if z<.01 else f'{z:.2f}%')
measure=pd.read_csv(base/'precise.csv').set_index(['key','case'])
table3=[['Fully obscured fields','Free lines','Fitted plan','Plan ±150 m','Plus cross pass']]
for label3,key in [('Z2L23   /   33.649°S','V2545-09945'),('Z2L18   /   34.528°S','V3332-09522')]:
    table3.append([label3,item(key,'box'),item(key,'gp_plan'),item(key,'gp_s150'),item(key,'gp_s150','both_pct')])
y=table(y+13,[8,152,234,333,425],table3,sz=9)
y=para(y+20,'Each case uses 16,384 fresh layouts of 32 points in a 200 m square. A layout counts only if every point is blocked. The final column adds a perpendicular set of lines to the shifted plan. At line 23 a wider 600 × 200 m field alone also lowers the shifted result to 0.63%.',9.8,14)
y=panel(y+10,'shade_check.png',.94)
y=small(y+10,'Of 4.29 million image samples, 7,169 were predicted to be obstructed at 150 m. They average 19.4 display levels darker than nearby comparisons. Matching slope weakens the pattern, especially at 200 m. Dark pixels do not prove shadow. No terrain blockage appeared at 720 Q13 samples.')
y=para(y+19,'Check Seabed Constructor missions around 28 February 2018 at 22 UTC before elevating line 23. A surface track passed within 400 m. The percentages above describe simulated geometry only.',9.9,14,col=teal,font='b')
foot(y,[('Shadow test',URL+'search/SHADING.md'),('Profiles',URL+'results/search/profiles.csv'),('Field calculations',URL+'search/REGIONAL.md'),('Survey controls',OPS+'98')])
head(4,'04    /    SOUTHERN TERRAIN','Check the other side of the ridge')
y=para(105,'The most useful terrain lead is 36.84321°S, 89.86499°E in Fugro block 16A. A test point at about 3,432 m depth sits behind a ridge when viewed from the inferred 17NW line. The nearest later surface segment in the available tracks is about 57 km away.')
y=panel(y+14,'ridge_view.png')
y=small(y+10,'The dashed lines on the image represent the two simulated viewpoints. Left to right runs northwest to southeast. The ridge rises 24 m above the orange ray. A point 850 m farther southeast gives a clear geometric view. Real towfish navigation and sonar quality are unknown.')
y=table(y+14,[8,232,364],[['Simulated survey','Fully hidden','Share of 16,384'],['Fitted lines, 1,000 m reach','6,458','39.42%'],['Larger 600 × 200 m field','1,079','6.59%'],['Repeat along similar lines','3,119','19.04%'],['Add perpendicular passes','592','3.61%'],['Add lines halfway between','0','0%']],dy=21)
y=para(y+21,'The fit uses numbered contact records, a 150 m lateral allowance and up to 5° of heading variation. A nearby image stripe agrees within 29 m. A competing stripe on the opposite side removes the simulated effect. Using all 1,110 m of recorded range instead of the 1,000 m accepted for detection lowers the compact result to 10.82%.',9.9,14)
y=para(y+20,'We screened 24,927 terrain centres, including controls, near two reference arcs. This site is about 15.0 and 12.9 nautical miles from them. No other public product appears within 1.5 km. These choices favour reviewable records. The coarse terrain model and deliberate selection of extreme cases prevent an estimate of detection probability.',9.9,14)
y=note(y+15,'The decisive check for 17NW','Retrieve 16NW–18NW, deviations, altitude, side-scan coverage, multibeam and infill. Look for a usable view from the southeast. A secondary example at 36.47678°S, 90.22477°E warrants the same test on 23NW–25NW. Neither location is a verified gap.')
foot(y,[('Fugro method, p. 223',OPS+'223'),('Terrain tests',URL+'search/REGIONAL.md'),('Alternative views',URL+'results/search/tow_stress.csv'),('Line fit',URL+'LINES.md')])
head(5,'05    /    IMAGE BLANKS','Could a seam explain the southern blank?')
y=para(105,'At 37.94154°S, 87.82790°E, a blank covers about 0.864 km² in a composite of four public sonar images. A small step on its southwest edge aligns with a stripe across the blank. This gives a place to look for a change of survey line or processing.')
y=panel(y+12,'southern_step.png')
y=small(y+9,'The white cross is the reference location. The dashed line estimates a stripe from image texture outside the central 800 m. Orange and green mark the two measurements. The dark rectangle has no public image values.')
label(y+28,'What the geometry rules out')
y=para(y+49,'A single straight strip 150 m wide could explain at most 24.4% of this blank. A more complicated acquisition problem, several missing strips or a processing boundary could still explain it. The small step and opposite stripe align within 15–30 m across 72 related fits. Removing the background adjustment changes the result.',10.1,14)
y=para(y+21,'Start at 37.93925°S, 87.82583°E. Check the handoff between 18A and 19A, especially 22NW and adjacent lines. Compare the original tow records, multibeam beneath the vehicle, infill and later coverage with what was published.',10.1,14)
y=note(y+17,'A separate northern blank','At 33.87390°S, 94.45410°E the public blank covers 1.487 km² near Go Phoenix line Z2L6. Check Z2L4, Z2L6 and Z2L8, including any multibeam fill. Both blanks are gaps in released imagery. Neither establishes a missing seabed survey.',True)
foot(y,[('Southern line study',URL+'LINES.md'),('Bounds',URL+'results/search/southern_bound.csv'),('Step analysis',URL+'search/README.md'),('Original search, p. 98',OPS+'98')])
head(6,'06    /    SATELLITE RECORDS','A satellite test for two dates')
y=para(105,'The best satellite follow-up is a small archive request. Two WorldView-2 acquisitions cover some of the same ocean three days apart. This is an opportunity to check for a repeated surface sighting. We did not have access to the licensed full-resolution imagery.')
y=panel(y+13,'worldview.png',.94)
y=small(y+8,'The two coloured outlines are catalogue footprints. A and B show where the two current models carry the selected starting area. All positions refer to the sea surface in 2014. No object has been identified.')
y=table(y+12,[8,115,290,393],[['Date in 2014','WorldView-2 ID','Parts','Lookup'],['29 March','103001002FB46800','P001','6.55 km²'],['1 April','103001002EA71D00','P003–P005','21 and 99 km²']],dy=22)
y=para(y+21,'Begin near 27.4135°S, 95.8755°E only if original data are available. Require a distinctive object, comparable surrounding water and a plausible second appearance before tracing anything backward. Only five of 180 tested drift settings met the buffered screen. We selected them after seeing the outcomes. Three-day errors on 15 regional buoys had medians of 19 and 33 km.',9.8,14)
y=para(y+21,'In the separate 23 March Pléiades material, four marks are distinct in the published photograph. Contrast alone also highlighted all 14 examples rated probably or possibly natural. A small change to one object’s response to wind dispersed the simulated group. Neither experiment narrows the seabed search.',9.8,14)
y=small(y+21,'Sources include NASA CMR catalogue footprints, modified Copernicus Marine Service GlobCurrent and GLORYS12 information, NOAA drifters and winds, and Geoscience Australia Record 2017/13. No commercial scene is reproduced. Full credits and methods are linked below.')
foot(y,[('WorldView analysis',URL+'search/WORLDVIEW.md'),('Pléiades test',URL+'search/PLEIADES.md'),('GA report','https://doi.org/10.11636/Record.2017.013'),('Image windows',URL+'results/search/wv_windows.geojson')],False)
c.save()
