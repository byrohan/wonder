"""Five repeats, controls for between-image weights, and an auditable figure."""
import argparse
import itertools
import numpy as np
from scipy.spatial.distance import pdist
from selection import (get,MODELS,CASES,N,SEED,SCALE,BENCH,kernels,weights,
                       matched_weights,norm,tv,origins,coords,objects,
                       album_positions,distance,null_scan,write_csv,OUT)
from sources import DATA

SEEDS=list(range(SEED,SEED+5))

def cached(model,case,obs,n,seed):
    path=DATA/'ensemble'/f'K-{model}-{case}-{n}-{seed}.npy'
    if not path.exists():
        raw=get(model,case,n,seed)
        print("kernels",model,case,seed,flush=True)
        k=kernels(raw,obs).mean(axis=0)
        np.save(path,k,allow_pickle=False)
    return np.load(path,allow_pickle=False)

def controls(a):
    primary=weights(a,'top')
    quartet=weights(a,'quartet_once')
    dropped=weights(a,'without_quartet')
    per_scene=1/np.bincount(a['scene'])[a['scene']]
    other=primary*(a['scene']!=4)
    return {'top':primary,'matched':matched_weights(a,primary),
            'quartet_once':quartet,'matched_once':matched_weights(a,quartet),
            'no_quartet':dropped,'matched_no_quartet':matched_weights(a,dropped),
            'all_detections':weights(a,'all_objects'),'equal_scenes':norm(per_scene),
            'no_scene4':norm(other),'matched_no_scene4':matched_weights(a,norm(other))}

def compare(grid,a,tables,full):
    w=controls(a)
    ng=len(grid)-len(BENCH)
    pts=coords(grid)[:ng]
    relations=[('top','matched'),('quartet_once','matched_once'),
               ('no_quartet','matched_no_quartet'),('top','all_detections'),
               ('top','equal_scenes'),('top','no_scene4'),('no_scene4','matched_no_scene4')]
    rows=[]
    pairs=[]
    profiles=[]
    nulls=[]
    for name,record in tables.items():
        for j,bw in enumerate(SCALE):
            # shape: replicates x origins x detections
            k=record[:,j,:ng]
            means=k.mean(axis=0)
            v={label:means@wt for label,wt in w.items()}
            if name=='surface_mix':
                nulls.append(dict(width_km=bw,**null_scan(a,means)))
                for i,r in enumerate(grid[:ng]):
                    profiles.append(dict(**r,width_km=bw,**{key:float('%.10g'%val[i]) for key,val in v.items()}))
                if bw==50 and full:
                    # Linear statistic for recomputing any weighting without funding
                    # the trajectories again. Keep one aggregate matrix only.
                    names=['s%d_p%d'%(s,p) for s,p in zip(a['scene'],a['point'])]
                    np.savetxt(OUT/'mean_scores50.csv',means,delimiter=',',fmt='%.8g',
                               header=','.join(names),comments='')
            for left,right in relations:
                p,q=v[left],v[right]
                seed_tv=tv(k@w[left],k@w[right])
                x,y=pts[np.argmax(p)],pts[np.argmax(q)]
                seed_profile=norm(k@w[left])
                kd=pdist(seed_profile,metric='cityblock')/2
                rows.append(dict(model=name,km=bw,left=left,right=right,
                    tv=round(float(tv(p,q)),7),min_seed=round(float(seed_tv.min()),7),
                    max_seed=round(float(seed_tv.max()),7),median_tv_across_seeds=round(float(np.median(kd)),7),
                    peak_lon=x[0],peak_lat=x[1],control_lon=y[0],control_lat=y[1],
                    shift_km=round(float(distance(x,y)),3)))
    for j,bw in enumerate(SCALE):
        for l,r in itertools.combinations([n for n in tables if not n.endswith('deep') and n!='surface_mix'],2):
            p,q=(tables[k][:,j,:ng].mean(axis=0)@w['top'] for k in (l,r))
            pairs.append(dict(km=bw,model1=l,model2=r,tv=round(float(tv(p,q)),7),
                shift_km=round(float(distance(pts[np.argmax(p)],pts[np.argmax(q)])),3)))
    if full:
        write_csv('robustness.csv',rows)
        write_csv('model_pairs.csv',pairs)
        write_csv('profiles.csv',profiles)
        write_csv('shuffle.csv',nulls)
    for row in rows:
        if row['model']=='surface_mix':
            print(row['km'],row['left'],row['right'],row['tv'],row['min_seed'],row['max_seed'],row['shift_km'])
    print('Across model pairs', [np.median([r['tv'] for r in pairs if r['km']==bw]) for bw in SCALE])
    print(nulls)

def main(n,seeds):
    a=objects()
    obs=album_positions(a)
    tables={f'{m}_{c}':np.stack([cached(m,c,obs,n,s) for s in seeds]) for m in MODELS for c in CASES}
    tables['surface_mix']=np.mean([v for k,v in tables.items() if not k.endswith('_deep')],axis=0)
    compare(origins(),a,tables,n==N and seeds==SEEDS)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=N)
    p.add_argument('--repeats',type=int,default=5,choices=range(2,6))
    a=p.parse_args()
    main(a.n,SEEDS[:a.repeats])
