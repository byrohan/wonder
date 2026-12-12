"""Run the local checker on F. Lilani's public map outlines, without survey inference."""
from compare_coverage import compare
from contacts import public
from grid import RESULTS
from evidence import export
SOURCES={
'atsb-2014-2017-all-coverage':'a5ce1816bbc5f10e31773051f8051d6acdbc88bf1607b4b8c6a242a9851d2ba4',
'oi-2018-coverage-traced':'eb805d03842d191cedacda4b5f203dde6600db42f5e3ba44ca105bd1a48148ed',
'atsb-2014-2017-gaps':'53beb41c14cf4cc2fdf86cac36d7b9ad13dff2132762cf3e550b4fd634096523'}
def run():
    sites=RESULTS/'MH370-records.geojson'
    results=[]
    for name,h in SOURCES.items():
        p=public(name+'.json','https://raw.githubusercontent.com/lilani-dk/mh370-open-search-map/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874/layers/'+name+'.geojson',h)
        rows=compare(sites,[p],repair=True)
        for row in rows:
            print(name,row['code'],row['intersection_pct'],row['min_distance_km'])
            results.append(dict(source=name,**row))
    export('public_comparison',results)
if __name__=='__main__':run()
