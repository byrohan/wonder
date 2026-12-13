"""Read the grid from fleet_grid.sh or the smaller default fleet_trials.py."""
from collections import defaultdict
from pathlib import Path
import argparse
import csv
import numpy as np

FIELDS=('any_strict','day_nominal','all_nominal','any_broad','early','day_air','later_sea')
def select(rows,**filters):
    return [x for x in rows if all(x[k]==v for k,v in filters.items())]


def load(files):
    data=[]
    for path in files:
        with open(path) as f:
            for r in csv.DictReader(f):
                data.append({k:v if k in ('season','sample','weight') else float(v) for k,v in r.items()})
    return data


def pct(values):
    return ' '.join(f'{x*100:5.1f}' for x in values)


def table(rows):
    base=select(rows,rate=0.,cross=0.,radius=90.)
    print('No added velocity, no offset. Sample examples. Columns as %')
    print('season axis sample windows IDs years',*FIELDS)
    for x in base:
        if x['axis']!=131 and (x['sample']!='all' or x['season']!='jja'):
            continue
        print(x['season'],int(x['axis']),x['sample'],int(x['n']),int(x['ids']),int(x['years']),
              pct(x[k] for k in FIELDS))
    for x in rows:
        assert abs(x['day_nominal']+x['no_hit']-1)<1e-7
        assert x['any_strict']<=x['day_nominal']<=x['all_nominal']<=x['any_broad']
    print('At 131 by season and weight, 90 NM, no offset, extrema over headings at each speed')
    for season in ('jja','all'):
        for sample in ('all','closest'):
            pick=select(rows,axis=131.,season=season,sample=sample,radius=90.,cross=0.)
            for s in sorted(set(x['rate'] for x in pick)):
                print(season,sample,s,*[pct([min(q),max(q)]) for k in FIELDS[1:4]
                                        for q in [[x[k] for x in pick if x['rate']==s]]])


def checks(rows,other):
    assert len(rows)==3*2*2*5*31*43
    assert len(other)==3*2*2*5*31*41
    # Align the separate early Itasca + late aircraft analysis with the same starts.
    cols=('radius','season','axis','cross','rate','bearing','sample')
    idx={tuple(x[c] for c in cols):x for x in rows}
    assert len(idx)==len(rows)
    two=defaultdict(list)
    for z in other:
        key=tuple(z[c] for c in ('radius','season','axis','offset','rate','heading','weight'))
        x=idx[key]
        assert all(x[k]==z[k] for k in ('n','ids','years'))
        assert abs(x['day_air']-z['late'])<1e-7
        assert abs(x['any_air']-z['late_some'])<1e-7
        if x['radius']==90 and x['season']=='jja' and x['rate']==0 and x['sample']=='all':
            two[x['cross']].append((x,z))
    print('Two-stage comparison at 90 NM, JJA, balanced, no added velocity')
    print('axis offset, early log / either log+air / early Jacobson / all day fleet+air')
    for offset in (0.,-11.):
        for x,z in two[offset]:
            if x['axis'] in (-100,-50,0,10,30,50,70,90,110,130,150,180):
                print(int(x['axis']),int(offset),pct([z['early'],z['either'],x['early'],x['day_nominal']]))
    print('At +131 NM. Percentages across the radius/offset/leeway sensitivity grid')
    print('season weight offset mode min/max IDs, min/max daylight, min/max all, min/max broad')
    for season in ('jja','all'):
        for weight in ('all','closest'):
            pick=select(rows,axis=131.,season=season,sample=weight)
            for case,f in [('radii',lambda x:x['rate']==0 and x['cross']==0),
                           ('offsets',lambda x:x['rate']==0),
                           ('all',lambda x:True)]:
                y=[x for x in pick if f(x)]
                print(season,weight,case,min(x['ids'] for x in y),max(x['ids'] for x in y),
                      *[pct([min(q),max(q)]) for k in FIELDS[1:4] for q in [[x[k] for x in y]]])
    print('Total matched two-stage rows',len(other))


def plot(rows):
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt
    ink='#102e42'
    sub='#455f70'
    paper='#faf9f4'
    teal='#026c6d'
    gold='#ba5328'
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'text.color':ink,
                         'axes.labelcolor':sub,'xtick.color':sub,'ytick.color':sub})
    f,a=plt.subplots(2,1,figsize=(12.6,8.6),height_ratios=[1,1],facecolor=paper)
    f.subplots_adjust(top=.83,bottom=.18,right=.95,left=.105,hspace=.44)
    f.text(.065,.93,'How the current changes the search',fontsize=22,weight='bold')
    f.text(.065,.881,'Replay of modern buoy motion along a hypothetical 157°–337° line through Howland Island.',fontsize=13)
    core=select(rows,season='jja',sample='all',rate=0.)
    plain=select(core,radius=90.,cross=0.)
    x=np.array(sorted(z['axis'] for z in plain))
    for ax in a:
        ax.set_facecolor(paper)
        ax.spines[:].set_visible(False)
        ax.set_xlim(-200,200)
        ax.set_xticks(np.arange(-200,201,50))
        ax.set_yticks([0,25,50,75,100],['0%','25%','50%','75%','100%'])
        ax.set_ylim(-3,104)
        ax.tick_params(length=0,pad=8)
        ax.grid(axis='y',c='#dcded9')
        ax.axvline(0,c='#879494',lw=1,ls=':')
        ax.axvspan(110,143,facecolor='#f5d6aa',alpha=.82)
        ax.axvline(131,c=gold,ls=':',lw=1.4)
    def line(ax,rows,k,label,color,style='-'):
        order=sorted(rows,key=lambda r:r['axis'])
        assert len(order)==len(x)
        y=100*np.array([z[k] for z in order])
        ax.plot(x,y,style,c=color,lw=2.4,label=label)
        ax.scatter([131],y[x==131],c=color,s=46,zorder=5,edgecolors=paper)
    a[0].set_title('Which paths came close to a ship or entered a flight area?',loc='left',fontsize=14,weight='bold',pad=10)
    line(a[0],plain,'any_broad','Wider ship reach, any flight time',gold)
    line(a[0],plain,'day_nominal','Ships by day, flight midpoints',teal)
    line(a[0],plain,'early','Early Itasca',sub,'--')
    a[0].legend(loc='upper left',frameon=False,fontsize=10,labelspacing=.32,borderaxespad=.15)
    a[0].text(126.5,94,'R47',ha='center',weight='bold',color='#7a4305')
    a[1].set_title('How much does this depend on the assumed line?',loc='left',fontsize=14,weight='bold',pad=10)
    for off,label,c,style in [(0,'Through Howland',teal,'-'),(-11,'Shift 11 NM toward 247°',gold,'--'),(11,'Shift 11 NM toward 067°',sub,':')]:
        line(a[1],select(core,cross=off,radius=90.),'day_nominal',label,c,style)
    a[1].legend(loc='upper left',frameon=False,fontsize=10,labelspacing=.32,borderaxespad=.15)
    a[1].set_xlabel('Distance from reference in nautical miles      •      negative toward 157°      /      positive toward 337°',labelpad=12)
    f.text(.064,.065,'Shaded band = gap under three related current estimates. Dots = 131 NM. No added leeway.',fontsize=11,weight='bold')
    f.text(.064,.03,'NOAA GDP, June–August starts within 90 NM, equal weight per buoy. Proximity is not detection or evidence of a crash site.',fontsize=10.5,color=sub)
    f.savefig('trials.png',dpi=135)


if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('--grid',action='store_true')
    args=arg.parse_args()
    if args.grid:
        t=load([f'out/fleet-{r}.csv' for r in (60,90,120)])
        table(t)
        checks(t,load([f'out/sweep-{r}.csv' for r in (60,90,120)]))
        plot(t)
    else:
        table(load(['out/fleet.csv']))
