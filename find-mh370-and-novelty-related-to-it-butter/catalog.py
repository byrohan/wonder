"""Public 2022 THREDDS metadata. Read archive HTML as data, not code."""
from pathlib import Path
from hashlib import sha256
from html import unescape
import re,requests,time,csv
from grid import RESULTS
from contacts import contacts
F=Path('cache/portal')
F.mkdir(exist_ok=True,parents=True)
PAGES=[
 ('','20220221134801','ia.txt','afa2621a9d88dfaf8078279cdc45ab2f9bcf09b11a39e39284e75c6c3bf292fb'),
 ('gis/','20220303032303','gis_old','c62863bbdaa5b9724a5437fb78829ca08cf94a2af8e4cb078d2fb39cef091bc1'),
 ('nav/','20220303032255','nav_old','fa27fa7a49c4d554c7c0ffc64a8da49538e2d41b64426ebb993f678f270cb551'),
 ('documents/','20220303032323','documents_old','a67220564816897c7607000e5ba5a97126dd9c131ad809f5c02e74a36ac58680'),
 ('final_processed/','20220303032309','final_old','dfdb65d8b639aee48fdfaaf1136b1bfb66c6e44565a9c87268b44629dc5ac5ff'),
 ('sidescan/','20220303032246','sidescan_old','d6e3d468bad6da38922d939120abbec010b8cb8dd763cc8ed0d05b2b77740660'),
 ('documents/contact_reports/','20220221134754','history/documents_contact_reports','c2ab2a1791880f22b0122fe4914f2e3852ca1effc73ece5a96a2049135c53088')]
def page(folder,stamp,name,digest):
    url=f'https://web.archive.org/web/{stamp}id_/https://dapds00.nci.org.au/thredds/catalog/iy57/{folder}catalog.html'
    p=F/name
    if not p.exists():
        time.sleep(4)
        r=requests.get(url,timeout=90)
        r.raise_for_status()
        p.parent.mkdir(exist_ok=True)
        p.write_bytes(r.content)
    assert sha256(p.read_bytes()).hexdigest()==digest,name
    out=[]
    for chunk in p.read_text().split('</tr>'):
        fields=[unescape(z) for z in re.findall(r'<tt>([^<]*)</tt>',chunk)]
        if len(fields)!=3:continue
        file,size,date=fields
        if file.endswith('/') or '.' in file:
            out.append(dict(item=folder+file,listed_size=size.strip(),modified_utc=date.replace('--',''),source=url))
    return out
def main():
    archive=[]; match=[]
    for row in PAGES:
        listing=page(*row)
        print(row[0],len(listing))
        if row==PAGES[-1]:break
        archive.extend(listing)
    names=[f['CONTACT_RE'] for f in contacts()]+['GP-031']
    for k in names:
        code=re.match(r'(?:[A-Z]+[-_]?)?\d+',k)
        if not code:continue
        found=[v for v in listing if re.search(r'(?<![a-zA-Z])'+re.escape(code.group())+r'(?!\d)',v['item'])]
        for f in found:match.append(dict(name=k,**f))
    for key,rows in [('archives',archive),('report_names',match)]:
        with (RESULTS/(key+'.csv')).open('w') as fp:
            writer=csv.DictWriter(fp,fieldnames=rows[0].keys(),lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    print('references',len({r['name'] for r in match}),'of',len(names),'missing',set(names)-{r['name'] for r in match})
    for r in match:
        if r['name'] in ('FE0194','FE0196','FD0215_2R_AUV','GP-031'):print(r['name'],r['item'],r['listed_size'])
if __name__=='__main__':main()
