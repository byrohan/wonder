"""Create a compact external brief from derived maps only. No network or personal data."""
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from pathlib import Path
from matplotlib import get_data_path
from grid import RESULTS

W,H=595.28,841.89
X,R=40,W-40
B=R-X
ink='#102c3a'
sub='#3b5560'
teal='#006d72'
light='#e8f4f2'
rust='#824215'
gold='#ffac36'
grey='#d1dee0'
code='https://github.com/byrohan/wonder/tree/79b63315c444733cace8636b1daac9f0931aa68c/find-mh370-and-novelty-related-to-it-butter'
site='https://wonder-production-053eea4a.up.railway.app/q/find-mh370-and-novelty-related-to-it'
atsb='https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf'
review='https://www.atsb.gov.au/sites/default/files/media/5781197/mh370-data-review-2022-final-report-v2.pdf'
ga='https://doi.org/10.4225/25/5b0cd3b139def'
contacts='https://www.arcgis.com/home/item.html?id=7b6fb4c4b44849cfaffcb4805513532e'
archive='https://web.archive.org/web/20220303032303id_/https://dapds00.nci.org.au/thredds/catalog/iy57/gis/catalog.html'
gp='https://mh370.radiantphysics.com/wp-content/uploads/2023/10/Contact-Investigation-Report-GP-merged.pdf#page=66'
ais='https://www.mh370-caption.net/index.php/armada-tracking/'
web='https://github.com/byrohan/wonder/tree/main/find-mh370-and-novelty-related-to-it-butter'
font=Path(get_data_path())/'fonts'/'ttf'
for face,f in [('R','DejaVuSans'),('B','DejaVuSans-Bold'),('M','DejaVuSansMono')]:
    pdfmetrics.registerFont(TTFont(face,str(font/(f+'.ttf'))))
path=RESULTS/'MH370-coverage-brief.pdf'
c=Canvas(str(path),pagesize=(W,H),pageCompression=1,invariant=1)
c.setAuthor('Butter | Wonder open research')
c.setTitle('MH370 | Requests for sonar coverage verification')
c.setSubject('Two interior image blanks and one map discrepancy in the original seabed search')
def box(x,y,w,h,color):
    c.setFillColor(HexColor(color));c.rect(x,H-y-h,w,h,fill=1,stroke=0)
def txt(x,y,s,size=10,face='R',color=ink,align='left',limit=None):
    w=pdfmetrics.stringWidth(s,face,size)
    if limit and w>limit:print('wide',w-limit,s[:50])
    c.setFillColor(HexColor(color));c.setFont(face,size)
    if align=='right':x-=w
    if align=='center':x-=w/2
    c.drawString(x,H-y,s)
    return w
def para(x,y,s,width=B,size=10.5,lead=14.8,color=ink,face='R'):
    words=s.split()
    line=''
    for word in words:
        trial=(line+' '+word).strip()
        if pdfmetrics.stringWidth(trial,face,size)>width:
            txt(x,y,line,size,face,color);y+=lead;line=word
        else:line=trial
    if line:txt(x,y,line,size,face,color);y+=lead
    return y
def link(x,y,s,url,size=8.4):
    w=txt(x,y,s,size,'B',teal)
    box(x,y+1.8,w,.48,teal)
    if url.startswith(code+'/') and not url.endswith('/results'):
        url=url.replace('/tree/','/blob/')
    c.linkURL(url,(x,H-y-3,x+w,H-y+size+2),relative=0,thickness=0)
    return x+w
def header(n):
    box(0,0,W,6,teal)
    txt(X,33,'MH370   /   SONAR COVERAGE VERIFICATION',9,'B',teal)
    txt(R,33,'12 DEC 2026    /    '+str(n).zfill(2)+' OF 04',8.8,'M',sub,'right')
    box(X,44,B,.65,grey)
def footer(n,urls):
    box(X,777,B,.6,grey)
    xx=X
    for label,url in urls:xx=link(xx,794,label,url)+17
    if xx>R+17:print('links too long',n,xx)
    txt(X,811,'Independent public-data analysis   /   Wonder · Butter     •     See page 4 for data sources and limitations.',8.25,'R',sub)
    c.showPage()
def headline(tag,title,subtitle):
    txt(X,69,tag,9,'B',teal)
    txt(X,102,title,24,'B',ink,limit=B)
    txt(X,125,subtitle,11,'M',sub,limit=B)
def explain(y,title,s):
    txt(X,y,title,12.2,'B',ink)
    return para(X,y+19,s)
def ask(y,s):
    y=max(y,664)
    if y>671:print('ask start',y)
    box(X,y,B,765-y,light)
    txt(X+13,y+21,'RECORDS REQUEST',9,'B',teal)
    stop=para(X+13,y+39,s,B-26,10.2,14.5)
    if stop>777:print('ask end',stop)
def face(name,alt,caption):
    c.drawImage(str(RESULTS/name),X,H-142-B/2,B,B/2,mask='auto')
    y=para(X,415,caption,B,8.7,12,sub)
    return max(y+14,454)
header(1)
headline('01   /   FIRST RECORDS CHECK','Southern image blank near 22NW','37.94154° S    87.82790° E     /     0.864 km²     /     WGS84')
y=face('south_map.png','south','Orange marks the continuous blank in the four public sonar images. The cross is a reference point for a file query. The background shows the deep-tow mosaic with adjusted contrast. North is up.')
y=explain(y,'Did the original sonar give a clear view here?',
'Please check this patch first. A usable pass with adequate visibility across the whole patch would resolve the question. The public images alone establish neither a missed survey area nor the presence of wreckage.')
y=explain(y+10,'What singles out this patch',
'Of the 17 largest enclosed holes in the deep-tow image, 16 have at least 99.92% fill in the public autonomous underwater vehicle (AUV) image. All 34,228 native pixel centres in this one are blank across the released layers. The closest public AUV pixel is 24.5 km from the cross.')
y=explain(y+10,'Why start with 22NW',
'Eight contact records constrain the likely line spacing. Several models put 22NW nearest the cross. Numbering may vary by block, and actual tracks may deviate. A missing export or a quality mask could explain the shape.')
ask(y+4,'Please check Fugro Discovery and Equator at the 18A/19A boundary. Start with 22NW, then 21NW, 23NW, adjoining outer strips and any later infill. Compare the attached S polygon with vehicle tracks, usable sonar limits, gap classifications and reruns. Please identify any residual area without an accepted pass.')
footer(1,[('Survey images',ga),('Recomputed areas',code+'/results/native.csv'),('Line analysis',code+'/LINES.md'),('Surface tracks',code+'/TRIPS.md'),('GIS files',code+'/results')])
header(2)
headline('02   /   SECOND RECORDS CHECK','Go Phoenix line Z2L6','33.87390° S    94.45410° E     /     1.487 km²     /     WGS84')
y=face('north_map.png','north','Orange shows the N polygon. The dashed cyan line is the fitted Z2L6 plan. The cross marks the reference point. The background is the Go Phoenix synthetic aperture sonar image with adjusted contrast. North is up.')
y=explain(y,'A named line from the original charts',
'The cross is 28 m northwest of a line fitted to eight Go Phoenix report charts. The adjacent lines are about 1.6 km away. Omitting one chart at a time gives 27 to 29 m. These numbers describe the consistency of the drawings. The actual vehicle position remains unknown.')
y=explain(y+10,'Why the original channels matter',
'Display code 243 repeats over unusually large uniform patches nearby. Of 16,723 constant four-by-four pixel blocks at that value, 16,087 are within 1 km of Z2L6. A shared processing step could cause the pattern. Those patches are excluded from the orange outline.')
y=explain(y+10,'Where later records could resolve it',
'Check Ocean Infinity logs around 15–17 March 2018 and 28 March 2025. Public surface tracks approached the outline, but the vessel positions do not show the routes or usable swaths of the AUVs.')
ask(y+4,'Please compare the N polygon with Zone 2 lines Z2L6, Z2L4 and Z2L8. Check both synthetic aperture sonar channels, multibeam data directly beneath the vehicle, clipping, shadow masks and repeat coverage. Use position first. The GP-031 report illustrates the line about 25 km away and does not date the pass here.')
footer(2,[('Go Phoenix source charts',gp),('Line and block audit',code+'/PHOENIX.md'),('Public image outlines',code+'/results/MH370-records.geojson'),('Record names',code+'/ARCHIVE.md')])
header(3)
headline('03   /   MAP DISCREPANCY   ·   LOWER PRIORITY','Equator survey marks at Site 1','34.97342° S  92.40173° E    to    34.76112° S  92.68169° E')
y=face('equator_map.png','Equator','Orange shows the E rectangle. Magenta points trace Equator markings in ATSB Figure 65. Teal squares show occupied blocks in the public AUV mosaic. UTM 46S, grid north up, 5 km grid. Symbols do not indicate swath widths.')
y=explain(y,'Positive evidence of earlier survey activity',
'All four public images are blank in this 34.77 km by 500 m strip. Yet all 32 map pixels along its axis carry the Equator AUV colour in ATSB Figure 65. Each pixel is roughly 1.5 km across. Check the original swaths before considering a new search.')
y=explain(y+10,'The public images can omit known data',
'FE0194, a sonar contact about 12 km beyond the rectangle, is blank in all four public images. This is direct evidence that a blank public pixel can coexist with a recorded observation. The contact provides no aircraft identification.')
y=explain(y+10,'Later operations',
'The closest recorded surface tracks were 5.26 km away on 29 January 2018 and 14.91 km away on 6 December 2026 in the current campaign. These dates can guide a records query. Ship positions alone cannot establish seabed coverage.')
ask(y+4,'Please check the 13A/13C boundary, January 2017 Equator AUV missions tM165 and M167, adjacent sorties and later infills. For Ocean Infinity, include 27–30 January and 21 February 2018, 23–26 February 2025 and 6 December 2026. Check vehicle navigation and actual swaths against the E rectangle.')
footer(3,[('ATSB Figure 65',atsb+'#page=97'),('Map calibration',code+'/FIGURE65.md'),('Contact checks',code+'/STRIP.md'),('Vessel tracking',ais),('Derived distances',code+'/TRIPS.md')])
header(4)
headline('04   /   VERIFICATION GUIDE','What would settle each question','WGS84 horizontal coordinates    /    Times are UTC where stated')
y=explain(159,'What to return',
'For each polygon, please provide usable coverage, dates, line identifiers and any areas of low confidence. A summary is useful if imagery cannot be shared.')
y+=10
for label,details in [('Covered','A usable pass or later infill covers the entire footprint. Retire the lead and record why the public mosaic differs.'),('Partial','Provide the residual boundary, quality category and any terrain shadow, excessive altitude or omitted sensor channel.'),('Unknown','Leave the location unresolved. Absence from a public visualisation or an older index does not establish that an area was never searched.')]:
    txt(X,y,label,10.5,'B',teal)
    y=para(X+78,y,details,B-78,10.2,14.5)+8
y=explain(y+6,'Where to look in the original archive',
'These folder names come from the 2022 NCI iy57 catalogue. I could not retrieve the underlying gap and navigation files from that archive.')
for q in ['gis/coverage/     gis/data_holidays/     gis/tracklines/','nav/Fugro_Equator/    nav/Fugro_Discovery/    nav/GoPhoenix/','documents/fugro_metadata_records/    documents/gophoenix_metadata_records/']:
    txt(X,y+4,q,9.4,'M',teal,limit=B);y+=15
y=explain(y+17,'How to use the attached boundaries',
'S and N reproduce the unsimplified, eight-connected image masks on a grid of 25,000 samples per degree. Their edges have metre-scale sampling, but survey position and display uncertainty are larger. E is a flat-ended rectangle in UTM 46S, 17.386 km² projected or 17.399 km² on WGS84. The KML and GeoJSON contain the same three shapes.')
y=explain(y+11,'What the ship records exclude',
'Across eight later trips, 5,741 of 5,742 recorded intervals exclude an approach within 100 km of S even at a hypothetical 60 kt with 10 km of position error, assuming correct times. A 79-hour gap starting 31 January 2018 remains unresolved. This test excludes neither other voyages nor distant AUV work. The track data end at 10:00 UTC on 12 December 2026.')
y=explain(y+9,'Sensitivity to image position',
'Under a hypothetical 100 m shift in the released images, about 57.8% of S and 53.4% of N samples remain blank. This supports a records check. It cannot distinguish an omitted export from a survey gap. The ranking does not estimate the probability of finding the aircraft.')
y+=5
print('p4 source starts',y)
box(X,y,B,.75,grey)
y=para(X,y+17,'Imagery derived from Geoscience Australia, © Governments of Australia, Malaysia and China, 2018, CC BY 4.0. We changed contrast and added projected masks. Public charts from ATSB, Fugro and Go Phoenix. Positions from MH370-CAPTION via F. Lilani and the December tracker. Wonder contributions include Cobalt, Pink, Olive and Coral. Analysis and checks by Butter.',B,8.65,12.3,sub)
print('p4 source ends',y)
footer(4,[('Historical index',archive),('GA contacts',contacts),('ATSB methods',atsb+'#page=95'),('CC BY 4.0','https://creativecommons.org/licenses/by/4.0/'),('Code and results',web),('Wonder',site)])
c.save()
