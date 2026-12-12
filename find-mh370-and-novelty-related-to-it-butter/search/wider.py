"""Distinguish missing metadata from geographically selective archives."""
from .orbit import *
import numpy as np
from grid import GEOD
def run():
    t=pd.read_csv(R/'metadata.csv')
    sel=t[(t.world>0)&(t.id.str.endswith('CSDA'))]
    print(len(sel))
    reports=[]
    for _,v in sel.iterrows():
        for loc,b in [('outer','75,-52,110,-24'),('west_aus','114,-33,117,-30')]:
            a=cmr('expanded_'+v.id+'_'+loc,dict(collection_concept_id=v.id,temporal=DATE.replace('/',','),page_size=200,bounding_box=b))
            d=[]
            for f in a:
                pts=f.get('polygons',[])
                if not pts:continue
                y,x=np.array([float(z)for z in pts[0][0].split()]).reshape(-1,2).mean(axis=0)
                d.append(GEOD.inv(91.355,-34.453,x,y)[2]*.001)
            reports.append(dict(name=v['name'],collection=v.id,bbox=b,first_page=len(a),closest_vertex_mean_km=min(d) if d else None))
            print(v['name'],loc,len(a),round(min(d)) if d else '',flush=True)
    pd.DataFrame(reports).to_csv(R/'metadata_wide.csv',index=False,float_format='%.2f')
if __name__=='__main__':run()
