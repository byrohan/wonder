"""Optimistic coverage limits on held-out and combined 2 NM grids."""
import argparse,csv
import numpy as np
from scipy.ndimage import label
from allocation import fractional,AREA,checks
from plans import families
from orbits import LO
from shapely.geometry import box,mapping
from shapely.ops import unary_union
from shapely.affinity import affine_transform
from sea import H,ROT
import json

def limits(a,b,name,split,include):
    data=[];shapes=[]
    for cost,goal in [(144,None),(400,None),(800,None),(1200,None),(None,.10),(None,.25),(None,.50)]:
        use=fractional(a,cost,goal)
        val=(a*use).sum((1,2))
        if cost:
            pick=np.zeros(use.shape,bool)
            pick.ravel()[np.argsort(-use.ravel(),kind='stable')[:cost//AREA]]=True
            best=np.sort(a.reshape(len(a),-1),axis=1)[:,-cost//AREA:].sum(1)
        else:
            pick=use>1.e-9
            assert val.min()>=goal-1.e-7
            seq=np.sort(a.reshape(len(a),-1),axis=1)[:,::-1].cumsum(1)
            best=(1+(seq<goal).sum(1))*AREA
        test=(b*pick).sum((1,2))
        train=(a*pick).sum((1,2))
        n=label(pick)[1]
        row=[name,len(a),split,cost,goal,use.sum()*AREA,val.min(),pick.sum()*AREA,train.min(),
             *np.percentile(test,[0,50,100]),n,best.min(),best.max()]
        print(name,split,cost,goal,'area min and whole NM2, min %, test %, pieces',
              np.round(np.r_[row[5],row[7],100*val.min(),100*test.min(),n],4),flush=True)
        data.append(row)
        if include and goal and split=='pool' and name in ['steady','adjusted','observed']:
            cells=[box(s,b,s+2,b+2) for s,b in (LO+np.argwhere(pick)*2)]
            poly=unary_union(cells)
            assert poly.is_valid and abs(poly.area-row[7])<1.e-6
            c=ROT.T.ravel()/60
            from shapely import orient_polygons
            geo=orient_polygons(affine_transform(poly,[*c,H[0]-360,H[1]]))
            shapes.append(dict(type='Feature',properties=dict(family=name,share=goal,
                name=f'{name} at least {int(goal*100)}% on pooled model grids',sqNM=int(row[7])),
                geometry=mapping(geo)))
    return data,shapes

def main(out,include):
    checks()
    names,groups,A,B=families(True)
    table=[];features=[]
    for group in ['steady','adjusted','observed','steering']:
        ix=groups[group]
        a=A[ix];b=B[ix];p=(a+b)*.5
        # All selected basic cases have equal weights per half.
        np.testing.assert_allclose(p.sum((1,2)),(a.sum((1,2))+b.sum((1,2)))/2.,atol=1.e-7)
        for x,y,part in [(p,p,'pool'),(a,b,'first'),(b,a,'second')]:
            d,f=limits(x,y,group,part,include)
            table+=d;features+=f
    if out:
        with open(out+'.csv','w',newline='') as f:
            w=csv.writer(f);w.writerow(['group','cases','split','budget','target','areaOpt','massOpt',
                'wholeArea','trainMin','testMin','testMedian','testMax','pieces','individualMin','individualMax'])
            w.writerows(table)
        if include:
            with open(out+'.geojson','w') as f:
                json.dump(dict(type='FeatureCollection',features=features),f,separators=(',',':'))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out');p.add_argument('--shapes',action='store_true')
    z=p.parse_args();main(z.out,z.shapes)
