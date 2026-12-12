"""Cross-check source block names in the GA DBF against the Wonder R28 grid."""
import csv
from shapely.geometry import Polygon,Point
from contacts import contacts, public, local, Transformer, SITES
from grid import RESULTS,GEOD
CORNERS='https://raw.githubusercontent.com/byrohan/wonder/59a87ee46efd43f0f5c03d4eadfda9a098b1efb5/find-mh370-and-novelty-related-to-it/results/a_block_corners.csv'
def corners():
    p=public('a_block_corners.csv',CORNERS,'46c17e744596db369d50ba49451be8f95aee6db5545be36b75f9b256c6d98a5c')
    with p.open() as f:
        return {(int(r['corner'].split('A')[0]),r['corner'].split()[-1]):(float(r['lon']),float(r['lat'])) for r in csv.DictReader(f)}
def polygons(t):
    c=corners()
    return {f'{b}A':Polygon([t(*c[k])for k in [(b-1,'NW'),(b-1,'SE'),(b,'SE'),(b,'NW')]])for b in range(10,21)}
def test():
    t=Transformer.from_crs(4326,32745,always_xy=True).transform
    fieldnames='id contact reported file_block in_A_grid nearest_A distance_to_A_m margin_m local_margin_m to_reported_m to_south_km file'.split()
    with (RESULTS/'blocks.csv').open('w') as fp:
        wr=csv.DictWriter(fp,fieldnames=fieldnames,lineterminator='\n')
        wr.writeheader()
        for f in contacts():
            xy=f['lonlat']
            pt=Point(*t(*xy))
            g=polygons(t)
            a=min(g,key=lambda k:g[k].distance(pt))
            inside=g[a].contains(pt)
            localg=polygons(local(*xy).transform)
            name=f['ACOUSTIC_S'].split('\\')[-1]
            row=dict(id=f['id'],contact=f['CONTACT_RE'],reported=f['BLOCK_NO'],file_block=f['sourceblock'],
                     in_A_grid=a if inside else '',nearest_A=a,distance_to_A_m=round(g[a].distance(pt),1),
                     margin_m=round(g[a].boundary.distance(pt),1) if inside else '',
                     local_margin_m=round(localg[a].boundary.distance(Point(0,0)),1) if inside else '',
                     to_reported_m=round(localg[f['BLOCK_NO']].distance(Point(0,0)),1) if f['BLOCK_NO'] in g else '',
                     to_south_km=round(GEOD.inv(*SITES[7],*xy)[2]/1000,2),file=name if f['sourceblock'] else '')
            wr.writerow(row)
            if (f['sourceblock'] and f['sourceblock']!=f['BLOCK_NO']) or (inside and a!=f['BLOCK_NO']) or (not inside and f['BLOCK_NO'] in g):
                print(row)
if __name__=='__main__': test()
