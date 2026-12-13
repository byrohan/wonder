"""Per-branch comparisons of visibility opportunities and destinations."""
import argparse,csv
import numpy as np
from dispatch import OUT,LO,SITES
from skyreport import sweep,coordinates


def read(n=20000,count=12,first=0,small=False):
    area=OUT/f'{n}_{int(small)}'
    tables=[]
    for i in range(first,first+count):
        with np.load(area/f'{i}.npz') as f:
            if i==first:
                labels=f['ids'].tolist();fields=f['fields'].tolist()
                names=f['names'].tolist()
                h=np.zeros_like(f['maps'],dtype=float)
            assert fields==f['fields'].tolist() and labels==f['ids'].tolist() and names==f['names'].tolist()
            v=f['values']
            assert np.isfinite(v).all() and np.min(v[...,-2:])>0
            z=f['maps']
            assert z.min()>=0 and z.sum((1,2)).max()<=1.000001
            h+=z/count
            tables.append(v.transpose(1,0,2,3))
    return labels,fields,np.stack(tables),dict(zip(names,h))


def best(h):
    a=sweep(h[None],10)[0]
    i=np.unravel_index(a.argmax(),a.shape)
    coord=LO+np.array(i)*4+10
    return [*coord,a[i],h.sum(),*coordinates(coord)]


def display(labels,fields,v,maps,save=None):
    print('shape',v.shape)
    avg=v.mean((0,2,3))
    rows=[]
    for i,key in enumerate(labels):
        fix,mode,burn,way,filt=key.split('_')
        x=dict(zip(fields,avg[i]))
        data=best(maps[key]) if key in maps else ['']*6
        rows.append([key,*data,v[:,i,:,:,-1].min(),*avg[i]])
        if fix=='base' and mode=='straight' and key in maps:
            print(key,'s,b',int(data[0]),int(data[1]),'peak% grid% lat lon',np.round([data[2]*100,data[3]*100,*data[4:]],3),
                  'mean r NM',round(x.get('radius',x.get('milage')),1),
                  'over200%, clip%',round(x['over200']*100,1),round(x['clip']*100,1))
    if save:
        with open(save,'w',newline='') as f:
            w=csv.writer(f)
            w.writerow(['case','s20','b20','max20','grid','lat','lon','minESS',*fields])
            w.writerows(rows)
    print('mean weight passing within 10 NM of target, then of any additional reference point beyond Baker/Howland')
    for fix in ('base','southstar'):
        for approach in ('straight','wait'):
            for condition in ('entry','silence'):
                for burn in ['nominal','higher','lower','reserve']:
                    q=f'{fix}_{approach}_{burn}_'
                    checks=['Nikunau','NikunauIdeal','Gardner','GardnerIdeal','McKean',
                            'McKeanIdeal','Arorae','AroraeIdeal','lineS','west','back']
                    z=[]
                    for name in checks:
                        key=q+name+'_'+condition
                        if key not in labels:continue
                        col=name.replace('Ideal','')+'10' if name not in ['lineS','west','back'] else 'other10'
                        z.append(avg[labels.index(key),fields.index(col)])
                    if z:print(q+condition,np.round(100*np.array(z),3).tolist())
    print('weather clip avg max',avg[:,fields.index('clip')].max())
    return rows


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--first',type=int,default=0)
    p.add_argument('--count',type=int,default=12)
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--small',action='store_true')
    p.add_argument('--csv')
    k=p.parse_args()
    display(*read(k.n,k.count,k.first,k.small),k.csv)
