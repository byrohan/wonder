"""Build north-up figures from the checked 5 m images and projected chart marks."""
import numpy as np
import shapely
from matplotlib import pyplot as plt,patheffects as pe
from grid import RESULTS,open_all,take,local,shapes,SITES,ROOT
from stripcheck import BOX,A,B,P,BACK
from phoenix import recover
from map65 import registration,masks
from matplotlib.colors import LinearSegmentedColormap

INK='#082a39'
TEAL='#00c6cb'
GOLD='#ffb244'
VIOLET='#c62275'
BG='#e9f1f2'
def decorations(ax,x,y,bar):
    # Distances are in km. Vertical is geographic north locally, or grid north on E.
    k=x/5
    ax.plot([-.92*x,-.92*x+bar],[-.8*y]*2,color='white',lw=2.1,solid_capstyle='butt',zorder=9,
            path_effects=[pe.Stroke(linewidth=4,foreground=INK),pe.Normal()])
    ax.text(-.92*x,-.8*y+.08*k,f'{bar:g} km',size=9,weight='bold',color='white',zorder=10,
            path_effects=[pe.Stroke(linewidth=2.6,foreground=INK),pe.Normal()])
    ax.text(.9*x,.75*y,'N',color='white',size=10,weight='bold',ha='center',zorder=9,
            path_effects=[pe.Stroke(linewidth=2.6,foreground=INK),pe.Normal()])
    ax.annotate('',xy=(.9*x,.74*y),xytext=(.9*x,.37*y),arrowprops=dict(facecolor='white',
                edgecolor=INK,width=2.5,headlength=10,headwidth=8),zorder=9)
    ax.set(xlim=(-x,x),ylim=(-y,y),aspect='equal')
    ax.set_axis_off()
def interior(code,ds,model):
    xmid,ymid=SITES[code]
    t=local(xmid,ymid)
    dx,dy=2.3,1.15
    if code==6:dx,dy=2.8,1.4
    xx,yy=np.meshgrid((np.arange(1920)+.5-960)*dx*1000/960,(np.arange(960)+.5-480)*dy*1000/480)
    lon,lat=t.transform(xx,yy,direction='INVERSE')
    values=take(ds,lon,lat)
    mask=shapely.contains_xy(shapes('records')[code],lon,lat)
    fig=plt.figure(figsize=(10,5))
    ax=fig.add_axes([0,0,1,1])
    lo,hi=(172,243) if code==7 else (5,241)
    cmap=LinearSegmentedColormap.from_list('sea',['#0d2433','#455965','#8698a0','#e7eded'])
    img=cmap(np.clip((values.astype(float)-lo)/(hi-lo),0,1))
    img[values==0]=[.03,.10,.15,1.]
    img[mask]=[1.,.67,.21,1.]
    ax.imshow(img,origin='lower',extent=(-dx,dx,-dy,dy),interpolation='nearest')
    if code==6:
        origin,ne,nw=model
        uv=np.array([origin+s*ne for s in (-3600,3600)])
        lin=np.array(t.transform(*BACK.transform(*uv.T))).T/1000
        ax.plot(*lin.T,'--',lw=1.8,color=TEAL,path_effects=[pe.Stroke(linewidth=3,foreground=INK),pe.Normal()])
    ax.plot(0,0,marker='+',ms=17,mew=2,color=INK,path_effects=[pe.Stroke(linewidth=4,foreground='white'),pe.Normal()])
    decorations(ax,dx,dy,1)
    fig.savefig(RESULTS/('south_map.png' if code==7 else 'north_map.png'),dpi=165)
    plt.close(fig)
def reconciliation():
    # Grid north up in UTM 46S. Plot chart pixels as points, without rescaling their widths to swath areas.
    _,coord=registration()
    m,_,_=masks()
    y,x=np.where(m)
    mid=(A+B)/2
    marks=(np.c_[*P.transform(*coord(x,y))]-mid)/1000
    occ=np.load(ROOT/'occupied.npy')
    centres=(np.c_[*P.transform(*occ.T)]-mid)/1000
    q=(BOX-mid)/1000
    fig=plt.figure(figsize=(10,5))
    ax=fig.add_axes([0,0,1,1])
    ax.set_facecolor(BG)
    ax.add_patch(plt.Rectangle((-35,-17.5),70,35,color=BG))
    for i in range(-30,31,5):
        ax.axvline(i,color='white',lw=.8,zorder=1)
        ax.axhline(i,color='white',lw=.8,zorder=1)
    for points,hue,sz,alpha in [(centres,'#07767e',14,.85),(marks,VIOLET,18,.8)]:
        keep=(abs(points[:,0])<35)&(abs(points[:,1])<17.5)
        ax.scatter(*points[keep].T,s=sz,c=hue,lw=0,alpha=alpha,marker='s' if hue!=VIOLET else 'o')
    ax.fill(*q.T,color=GOLD,lw=1,ec=INK,zorder=5)
    for label,point,direction in [('SW',A,-1),('NE',B,1)]:
        xx,yy=(point-mid)/1000
        ax.annotate(label,(xx,yy),xytext=(xx+5*direction,yy),fontsize=10,fontweight='bold',va='center',ha='center',
                    color=INK,arrowprops=dict(arrowstyle='-',color=INK,lw=1.2),zorder=7,
                    bbox=dict(fc=BG,ec='none',pad=2))
    decorations(ax,35,17.5,10)
    fig.savefig(RESULTS/'equator_map.png',dpi=165)
    plt.close(fig)
if __name__=='__main__':
    d=open_all()
    interior(7,d['tow'],None)
    interior(6,d['gp'],recover()[6])
    reconciliation()
