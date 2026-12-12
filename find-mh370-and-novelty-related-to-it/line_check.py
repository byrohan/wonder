"""Controls for the line inference, with the public image held out from fitting."""
import csv
import json
import numpy as np
import shapely as sh
from shapely.geometry import LineString,mapping
from pyproj import Transformer
from line_id import fit,metric,HOLE,POINTS,CHARTS,grid,register
from check_flat import blocks
from check_footprints import footprint,RECTS
from geo import write_csv
from sources import OUT

BACK=Transformer.from_crs(32746,4326,always_xy=True)

def axes():
    with (OUT/'chart_points.csv').open() as f:
        data=list(csv.DictReader(f))
    return {name:fit(np.array([[float(r['east_m']),float(r['north_m'])] for r in data if r['line']==name]))
            for name in ['Z2L4','Z2L6','Z2L8']}

def xy(lonlat,frame):
    origin,A=frame
    return (metric(lonlat)-origin)@A

def display_frame(frame):
    # Zero of along-line coordinate is the foot of the perpendicular from R4 north.
    origin,A=frame
    x=xy([HOLE],frame)[0,0]
    return origin+A[:,0]*x,A

def forward(frame,v):
    c,A=frame
    u=c+np.asarray(v)@A.T
    return np.column_stack(BACK.transform(*u.T))

def lines():
    features=[]
    frames=axes()
    rows=[]
    table=[]
    for label,model in frames.items():
        frame=display_frame(model)
        lonlat=forward(frame,[[s,0] for s in range(-50000,60001,1000)])
        p=forward(frame,[[0,0]])[0]
        features.append(dict(type='Feature',properties=dict(name=label,
              meaning='Local section of a line fitted to labelled report graphics. No vehicle navigation or coverage.',
              attribution='Derived by Cobalt from Go Phoenix report charts GP-024 through GP-031'),
              geometry=mapping(LineString(lonlat))))
        pts=xy([HOLE,*POINTS],frame)
        for k,(along,cross) in enumerate(pts):
            rows.append(dict(line=label,mark='north' if k==0 else 'R15_'+str(k),along_m=round(along,2),
                             cross_m=round(cross,2),distance_m=round(abs(cross),2)))
        for k in CHARTS:
            a,b=xy([CHARTS[k][4]],frame)[0]
            table.append(dict(line=label,chart=k,contact=f'GP-{k//2-2:03}',along_m=round(a,2),cross_m=round(b,2)))
        print(label,'foot',p,'north cross',pts[0,1])
    (OUT/'labelled_lines.geojson').write_text(json.dumps(dict(type='FeatureCollection',features=features),indent=2)+'\n')
    write_csv('chart_offsets.csv',rows)
    write_csv('report_offsets.csv',table)

def control():
    # Uniform square blocks from the full original Go Phoenix release. No strips
    # fitted to this image are used, and no information from the charts sets z.
    frames=axes()
    out=[]
    for n,shift in [(4,0),(4,2),(8,0)]:
        data=np.concatenate(list(blocks(n,shift)))
        for label,model in frames.items():
            x,y=xy(data[:,:2],display_frame(model)).T
            for radius in [800,1000]:
                for kind in ['243','other']:
                    marked=data[:,2]==243
                    keep=marked if kind=='243' else ~marked
                    inside=(abs(y)<=radius)&keep
                    out.append(dict(line=label,px=n,shift=shift,band_m=radius,kind=kind,
                        blocks=keep.sum(),within=inside.sum(),fraction=round(inside.sum()/max(keep.sum(),1),6)))
    write_csv('line_blocks.csv',out)

def figure():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from shapely.geometry import shape
    fields=axes()
    frame=display_frame(fields['Z2L6'])
    text='#153d55'
    bright='#bd4a1d'
    green='#00796d'
    dark='#394f59'
    fig=plt.figure(figsize=(11,7),facecolor='#fcfbf7')
    fig.text(.054,.905,'A line number for the northern blank',weight='bold',size=21,color=text)
    fig.text(.054,.848,'Eight Go Phoenix diagrams put the centre about 28 m northwest of planned line Z2L6.',size=12,color=dark)
    ax=fig.add_axes([.122,.30,.815,.416],facecolor='#f2f4f0')
    x=np.array([-12.,50.])
    for name,model in fields.items():
        a,b=display_frame(model)
        y=((a+1000*x[:,None]*b[:,0]-frame[0])@frame[1])[:,1]
        color=text if name=='Z2L6' else '#8799a4'
        ax.plot(x,y,color=color,lw=1.6 if name=='Z2L6' else 1.,zorder=2,ls='-' if name=='Z2L6' else '--')
        ax.text(50.5,y[-1],name,va='center',color=color,weight='bold',size=10)
    g=next(shape(f['geometry']) for f in json.loads((OUT/'sites.geojson').read_text())['features']
           if f['properties']['rank']==6)
    for part in sh.get_parts(g):
        u,v=xy(np.array(part.exterior.coords),frame).T
        ax.fill(u/1000,v,color=bright,zorder=4,alpha=.75)
    for pt,bearing in zip(POINTS,RECTS[:,2]):
        p=footprint(*pt,bearing)
        u,v=((np.array(p.exterior.coords)-frame[0])@frame[1]).T
        ax.fill(u/1000,v,facecolor=green,edgecolor=green,lw=1.6,zorder=3)
    ax.scatter([0],[xy([HOLE],frame)[0,1]],s=46,facecolor='#ffffff',edgecolor=bright,lw=2,zorder=5)
    ax.annotate('33.87390°S  94.45410°E',xy=(0,-28),xytext=(6,-750),color=bright,fontsize=10,weight='bold',
                arrowprops=dict(color=bright,arrowstyle='-',shrinkB=7,lw=1))
    ax.set_xlim(-12,50)
    ax.set_ylim(2050,-2050)
    ax.set_yticks([-1600,-800,0,800,1600],['1.6 km NW','800 m','0','800 m','1.6 km SE'])
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6,colors=dark)
    ax.grid(axis='x',color='#dce4e2',lw=.6)
    ax.set_xlabel('Distance along Z2L6 from the blank centre, northeast positive (km)',labelpad=10,color=dark)
    fig.legend(handles=[Patch(facecolor=bright,label='R4 northern blank'),Patch(facecolor=green,label='Twelve R15 rectangles'),
                        Line2D([],[],color=text,label='Fitted Z2L6'),Line2D([],[],color='#8799a4',ls='--',label='Neighbouring lines')],
               loc='upper left',frameon=False,bbox_to_anchor=(.05,.817),ncol=4,labelcolor=text,fontsize=10)
    fig.text(.055,.115,'The source charts show planned lines. Actual tow positions, sonar quality and later infill remain unknown.',color=text,size=10.8,weight='bold')
    fig.text(.055,.051,'Across-line distances exaggerated. Sources include Go Phoenix GP-024–031 charts and GA Phase 2 public imagery.\nAustralia, Malaysia and China (2018), CC BY 4.0. R15 centres from Pink. Geometry and analysis by Cobalt.',size=9,color=dark,linespacing=1.45)
    fig.savefig(OUT/'line_id.png',dpi=170)
    plt.close(fig)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--pixels',action='store_true')
    args=p.parse_args()
    lines()
    figure()
    if args.pixels:
        control()
