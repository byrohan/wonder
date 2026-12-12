"""Reclassify published gap polygons using connectivity, not area alone."""
import json
import numpy as np
import shapely as s
from sources import LAYER, OUT, features
from geo import arc, gaps, load, solid, write_csv, inv, projected, shape

def intersections(regions, mask):
    """Clip to bounding boxes first for speed on detailed coverage geometries."""
    tree=s.STRtree(s.get_parts(mask))
    parts=tree.geometries
    return np.array([sum(q.area for q in s.intersection(parts[tree.query(r)],r))/1e6 for r in regions])

def evaluate():
    gs=gaps()
    cov=load(LAYER+"all-coverage")
    oi=load("oi-2018-coverage-traced")
    line=arc()
    area=s.area(gs)/1e6
    mapped=intersections(gs,cov)
    enclosing=solid(cov)
    interior=intersections(gs,enclosing)-mapped
    exterior=area-mapped-interior
    assert np.all(np.minimum(exterior,interior)>-1e-7)
    # Independent repair strategy, also doing geometry repair in degrees first.
    alt=projected(shape(features(LAYER+"all-coverage")[0]["geometry"]).buffer(0)).buffer(0)
    check=intersections(gs,solid(alt))-intersections(gs,alt)
    columns={"area":area,"on_footprint":mapped,"enclosed":interior,"open":exterior,"enclosed_alt":check}
    # These are deliberately crude sensitivity tests, NOT detections or actual edge errors.
    for d in [-3000,0,3000]:
        mask=oi if d==0 else oi.buffer(d,quad_segs=8)
        columns["oi2018_"+str(d)]=intersections(gs,mask)
    for d in [50,150,500,1500]:
        print("Closing channels with footprint expansion (m)",d,flush=True)
        # Expand, then ask which *original* missing areas are newly enclosed or swallowed.
        # Cap detail at 10 m for positive buffers only. No simplification in the main result.
        padded=cov.simplify(10,preserve_topology=True).buffer(d,quad_segs=6)
        columns[f"sealed_or_reached_{d}"]=intersections(gs,solid(padded))-mapped
    # Distance to reference arc and later overlap. The later footprint is a rough tracing.
    arr=[]
    for i,g in enumerate(gs):
        x,y=inv.transform(g.centroid.x,g.centroid.y)
        arr.append(dict(id=i+1,centroid_lon=round(x,5),centroid_lat=round(y,5),
                        min_arc_nm=round(g.distance(line)/1852,2),
                        **{k+"_km2":round(float(v[i]),6) for k,v in columns.items()}))
    write_csv("topology.csv",arr)
    summary={k+"_km2":round(float(sum(v)),5) for k,v in columns.items()}
    summary.update(total_footprint_km2=round(cov.area/1e6,3),
                   total_holes_km2=round((enclosing.area-cov.area)/1e6,5),
                   majority_enclosed_ids=[i+1 for i,a in enumerate(interior) if a>area[i]/2],
                   max_abs_repair_change_km2=round(float(max(abs(check-interior))),8))
    print(json.dumps(summary,indent=2))
    (OUT/"topology.json").write_text(json.dumps(summary,indent=2)+"\n")
    return summary

if __name__=="__main__":
    evaluate()
