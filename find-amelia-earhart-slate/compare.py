"""Near-surface displacement replay at the Howland finalist squares."""
import csv
from pathlib import Path
from time import perf_counter
import numpy as np
from sample import Archive, weights, by_group, CENTERS
from sea import BOXES, END, tiles
from replay import STATS, evaluate


def summarize(z,ix,values):
    ids=z.ids[ix]
    years=z.year[ix]
    m=by_group(values,ids)
    mean=m.mean(axis=0)
    jy=np.array([np.average(values[years!=year],axis=0,weights=weights(ids[years!=year]))
                 for year in np.unique(years)]) if len(np.unique(years))>1 else np.full((1,len(mean)),np.nan)
    return dict(starts=len(ix),ids=len(m),years=len(np.unique(years)),
                **dict(zip(STATS,mean*100)),min_year_out=100*jy[:,9].min(),max_year_out=100*jy[:,9].max())


def table(data,name,cols=('24h','48h','7d','ships','flights','both','union','all_hours','r3','r10','min_year_out','max_year_out')):
    print('\n',name,'  n IDs years',*cols)
    for r in data:
        if r['case']==name:
            print(r['box'],r['starts'],r['ids'],r['years'],*(round(r[k],2) for k in cols))


def save(data,name):
    with open(Path('sources')/name,'w') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]))
        w.writeheader()
        w.writerows(data)


def compare():
    start=perf_counter()
    z=Archive()
    data=[]
    def case(name,k,ix,v):
        if not len(ix):return
        row=dict(case=name,box=k,**summarize(z,ix,v))
        data.append(row)

    for j,(k,c) in enumerate(CENTERS.items()):
        print(k,'at',round(perf_counter()-start,1),'s',flush=True)
        # Eligible nearby June-August starts. Compute the broad group once.
        ix=z.select(c,radius=150)
        paths=z.paths(ix)
        g=tiles(20)[j]
        v=evaluate(paths,g)
        keep=np.linalg.norm(z.xyz[ix]-c,axis=1)
        for r in [60,90,120,150]:
            ok=keep<=r
            case('r'+str(r),k,ix[ok],v[ok])
        ok=keep<=90
        i=ix[ok]; w=v[ok]
        path=paths[ok]
        # Nearest valid time per ID, then earliest for ties.
        rank=np.lexsort((z.t[i],keep[ok],z.ids[i]))
        choose=rank[np.unique(z.ids[i][rank],return_index=True)[1]]
        case('closest',k,i[choose],w[choose])
        for name,kwargs in [('two_hours',dict(delay=2)),('solar',dict(level='solar')),
                            ('twilight',dict(level=-6.)),('astronomical',dict(level=-18.)),
                            ('start',dict(phase=0.)),('end',dict(phase=1.)),
                            ('expand',dict(margin=3.)),('contract',dict(margin=-3.))]:
            case(name,k,i,evaluate(path,g,**kwargs))
        for n in [10,40]:
            case('grid'+str(n),k,i,evaluate(path,tiles(n)[j]))
        # Censoring checks. Only interpret the first 48 h for short paths.
        for name,extra in [('short',dict(hours=48)),('bare_short',dict(hours=48,drogue=0)),
                           ('bare',dict(drogue=0)),('all_months',dict(summer=False))]:
            ix2=z.select(c,**extra)
            if not len(ix2):continue
            h=extra.get('hours',END)
            values=evaluate(z.paths(ix2,h),g,hours=h)
            if h==48:
                values[:,4:]=np.nan
            case(name,k,ix2,values)
        # Save only local work arrays for follow-up calculations.
        np.savez_compressed('sources/results_'+k+'.npz',indices=i,by_window=w)
    save(data,'nearby.csv')
    for name in ['r90','r60','r120','closest','short','bare_short','bare','all_months','two_hours','twilight']:
        table(data,name,('24h','48h') if 'short' in name else ('24h','48h','7d','ships','flights','union','min_year_out','max_year_out'))
    print('elapsed seconds',round(perf_counter()-start,1))


def paired(z,centers,radius,label,summer=True):
    # Pool the union of qualifying start positions; apply EVERY displacement
    # to ALL origins. This attributes differences to geography alone.
    idx=np.unique(np.concatenate([z.select(CENTERS[k],radius=radius,summer=summer) for k in centers]))
    p=z.paths(idx)
    g=tiles(20)
    vals=np.stack([evaluate(p,g[list(BOXES).index(k)]) for k in centers],axis=1)
    means=by_group(vals,z.ids[idx])
    print('paired',label,'radius',radius,'summer',summer,'starts',len(idx),
          'IDs',len(means),'years',len(np.unique(z.year[idx])))
    for col in ['24h','48h','7d','ships','flights','union']:
        a=means[:,:,STATS.index(col)]
        print(col,*np.round(100*a.mean(0),2),
              'first vs second by ID >, <, tie',
              *(int((op(a[:,0]-a[:,1],0)).sum()) for op in (np.greater,np.less,np.equal)))
    return idx,vals


if __name__=='__main__':
    compare()
    z=Archive()
    paired(z,['A','B'],90,'10 NM')
    paired(z,['N','E','E2'],90,'20 NM')
