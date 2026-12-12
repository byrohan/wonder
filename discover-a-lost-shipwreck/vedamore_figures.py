"""Static research figures. Use the local survey data and measured offsets only."""
from pathlib import Path
from hashlib import sha256
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from matplotlib import rcParams
from matplotlib import font_manager
from seabed import MAL, cutout, plane
from grids import archive, members, open_member
from contact import preview
from navigation import LIGHTS, variation, forecasts, intersection, to_utm, association, gsi, ukho, GEOD
from fetch import CACHE

OUT=Path('results')
INK='#102b3d'
SEA='#006961'
MUTE='#466173'
PAPER='#f8f6ef'
RULE='#c9d2cc'
RED='#af4230'
NAVY='#0a2233'
WHITE='#f4f5ec'
GREY='#b4c9d2'
AQUA='#66e4cd'
ORANGE='#ffa374'
FACE='Avenir Next'
SER='Georgia'
MONO='Menlo'
available={f.name for f in font_manager.fontManager.ttflist}
if FACE not in available:
    FACE='DejaVu Sans'
if SER not in available:
    SER='DejaVu Serif'
if MONO not in available:
    MONO='DejaVu Sans Mono'
rcParams.update({'font.family':FACE,'savefig.dpi':160,'figure.dpi':100,
                 'axes.unicode_minus':True,'axes.titlesize':15})
def txt(f,x,y,t,size=13,c=INK,fam=FACE,b='normal',align='left',**kw):
    return f.text(x,y,t,fontsize=size,color=c,fontfamily=fam,fontweight=b,
           ha=align,va='center',**kw)

def line(f,x1,y1,x2,y2,color=RULE,lw=.8):
    f.add_artist(Line2D([x1,x2],[y1,y2],linewidth=lw,color=color,transform=f.transFigure))

def page(k,kicker,title,sub,dark=False):
    f=plt.figure(figsize=(12,8),facecolor=NAVY if dark else PAPER)
    fc,ac,mc=(WHITE,AQUA,GREY) if dark else (INK,SEA,MUTE)
    txt(f,.05,.937,'SS VEDAMORE    /    '+kicker,11,ac,MONO)
    txt(f,.95,.937,'0'+str(k)+'   /   03',11,ac,MONO,align='right')
    txt(f,.049,.846,title,29,fc,SER)
    txt(f,.05,.775,sub,14,mc)
    return f

def finish(f,name,credit,dark=False):
    line(f,.05,.091,.95,.091,'#355063' if dark else RULE)
    txt(f,.05,.052,credit,10.4,GREY if dark else MUTE)
    f.savefig(OUT/name,metadata={'Title':name,'Author':'Analysis of public survey and documentary records'})
    plt.close(f)

def elevation(site):
    # Work directly from MAL21_01. Never save the location as part of the plot.
    path=archive(MAL)
    for name in members(path):
        with open_member(path,name) as survey:
            i,j=survey.index(site.x, site.y)
            if 0<=i<survey.height and 0<=j<survey.width:
                z,x,y=cutout(survey,site.x,site.y,300)
                h,_=plane(z,x,y)
                assert round(np.nanmax(h),2)==6.58
                return h,x,y
    raise ValueError('Catalogue point is outside the coverage of the survey')


def images():
    site,record,_=association('VEDAMORE',gsi(),ukho())
    assert np.allclose([site.wrecklen_m,site.wreckwid_m,record.L,record.B],[140,20,136.6,14.6])
    preview(site)
    src=CACHE/'contact-preview.jpg'
    assert sha256(src.read_bytes()).hexdigest()=='902a0271f991fe2541d34541f5a9a4d75d48e994d7c5bd44f82e120a44dac25a'
    fig=page(1,'SONAR   /   2021','The wreck without a name',
             'The survey lists a 140 × 20 m site. Vedamore measured 136.6 × 14.6 m.')
    for x,t in [(.05,'Survey catalogue'),(.514,'Height above the local seabed')]:
        txt(fig,x,.687,t,15,INK,FACE,'bold')
    # The published catalogue graphic is shown at its original colours.
    # Use the original scale bar to set a 252 m viewing window around the two features.
    a=fig.add_axes([.05,.295,.436,.35])
    a.imshow(plt.imread(src),interpolation='nearest',origin='upper')
    ppm=609/450
    a.set_xlim(368-126*ppm,368+126*ppm)
    a.set_ylim(405+126*ppm*.35/(1.5*.436),405-126*ppm*.35/(1.5*.436))
    a.axis('off')
    b=fig.add_axes([.514,.295,.436,.35])
    h,x,y=elevation(site)
    ext=[x.min()-2.5,x.max()+2.5,y.min()-2.5,y.max()+2.5]
    cm=LinearSegmentedColormap.from_list('localrelief',[(0,'#061c37'),(.20,'#123751'),(.24,'#19556f'),(.32,'#1b9090'),(.48,'#64ceb2'),(.73,'#f2dc69'),(1,'#fff69a')])
    m=b.imshow(h,extent=ext,cmap=cm,vmin=-2,vmax=6.6,interpolation='nearest',origin='upper')
    b.set_xlim(-100,152)
    b.set_ylim(-126*.35/(1.5*.436),126*.35/(1.5*.436))
    b.axis('off')
    for ax,mid,offset,unit,sign in [(a,368,405,ppm,-1),(b,26,0,1,1)]:
        ax.plot(np.array([-113,-63])*unit+mid,[offset-sign*unit*55]*2,c='white',
                lw=2.4,solid_capstyle='butt')
        ax.text(mid-88*unit,offset-sign*unit*49,'50 m',color='white',fontsize=11,
                ha='center',va='bottom',fontweight='bold')
    i,j=np.unravel_index(np.nanargmax(h),h.shape)
    b.annotate(f'{h[i,j]:.2f} m',xy=(x[i,j],y[i,j]+3),xytext=(-65,39),color=WHITE,
               fontsize=13,weight='bold',arrowprops={'arrowstyle':'-','color':WHITE,'lw':1.2})
    txt(fig,.05,.251,'INFOMAR  /  catalogue detail',11.5,MUTE)
    txt(fig,.514,.251,'Mallet survey  /  5 m grid',11.5,MUTE)
    c=fig.colorbar(m,cax=fig.add_axes([.755,.249,.191,.011]),orientation='horizontal')
    c.outline.set_visible(False)
    c.set_ticks([-2,0,2,4,6],labels=['−2','0','2','4','6 m'])
    c.ax.tick_params(labelsize=9.5,length=0,pad=2,colors=MUTE)
    txt(fig,.05,.154,'Both views show a main rise and a smaller one. Neither shows a continuous 140 m hull.',12.6)
    finish(fig,'vedamore-sonar.png','Source   INFOMAR • Geological Survey Ireland and Marine Institute, CC BY 4.0. Catalogue detail at left, local relief calculated at right.')

def bearings():
    fig=page(2,'NAVIGATION   /   7 FEB 1917','What if the captain used magnetic north?',
             '“20 miles south Bull Rock, 20 miles west Fastnet”   —   U.S. diplomatic telegram, 13 February 1917',True)
    lights=np.array([to_utm.transform(x,y) for _,x,y,_ in LIGHTS])
    origin=lights[1]
    starts=(lights-origin)/1e3
    decl=[variation(x,y) for _,x,y,_ in LIGHTS]
    for k,(hdr,off,col) in enumerate([('True north',[0,0],ORANGE),('Magnetic north in 1917',decl,AQUA)]):
        ends=(forecasts(off)-origin)/1e3
        gap=np.linalg.norm(ends[1]-ends[0])
        if k:
            wreck=association('VEDAMORE',gsi(),ukho())[0]
            assert round(np.linalg.norm(to_utm.transform(*intersection(off)) - np.array([wreck.x,wreck.y]))/1000,2)==2.81
        assert abs(gap-(1.264 if k else 18.436))<.002
        xpos=.05+k*.467
        txt(fig,xpos,.673,hdr,15,WHITE,FACE,'bold')
        txt(fig,xpos+.431,.673,f'{gap:.2f} km apart',13,col,FACE,'bold','right')
        ax=fig.add_axes([xpos,.235,.433,.393])
        ax.set_xlim(-8,58)
        ax.set_ylim(-41,4.8)
        ax.set_aspect('equal')
        ax.axis('off')
        for xx in np.arange(-5,58,5):
            ax.axvline(xx,color='#183749',lw=.7)
        for yy in np.arange(-40,5,5):
            ax.axhline(yy,color='#183749',lw=.7)
        for i,(p,q) in enumerate(zip(starts,ends)):
            ax.plot(*np.stack((p,q)).T,color=col,lw=2.15,solid_capstyle='butt')
            ax.scatter(*p,color=WHITE,marker='^',s=57,zorder=4)
            ax.text(p[0]+(2 if i else 0),p[1]+(0 if i else 3.6),LIGHTS[i][0],ha='left' if i else 'center',va='center',color=WHITE,fontsize=12,weight='bold')
        ax.plot(*ends.T,lw=1.6,color=WHITE,ls=(0,(2,2)))
        for q in ends:
            ax.scatter(*q,color=col,s=37,zorder=4,edgecolor=NAVY,linewidth=.75)
        mid=ends.mean(axis=0)
        if k:
            ax.annotate('1.26 km',xy=mid+[1,-1],xytext=(23,-38.8),fontsize=12,va='center',
                        color=col,arrowprops={'arrowstyle':'-','lw':.9,'color':GREY})
        else:
            ax.text(9.5,-31,'18.44 km',fontsize=12,va='center',color=col)
        ax.plot([43,53],[-37,-37],color=GREY,lw=1.7)
        ax.text(48,-35.5,'10 km',ha='center',va='bottom',color=GREY,fontsize=10)
    line(fig,.498,.236,.498,.697,'#345266')
    txt(fig,.05,.178,'Each line runs 20 nautical miles from a lighthouse. The dots show the two implied positions of the ship.',13,WHITE)
    txt(fig,.05,.13,'The magnetic bearings cross 2.81 km from the unnamed wreck. The telegram leaves the compass convention open.',11.4,GREY)
    finish(fig,'vedamore-bearings.png','Sources   FRUS 1917, Supplement 1, Volume 1, document 132   •   Commissioners of Irish Lights   •   IGRF-14 magnetic field model',True)

def salvage():
    site,record,fixes=association('VEDAMORE',gsi(),ukho())
    dist=np.array([GEOD.inv(site.longitude,site.latitude,f.lon,f.lat)[2]/1e3 for f in fixes.itertuples()])
    assert len(dist)==4 and np.allclose(dist[:2],[1.493,19.351],atol=.002)
    for quote in ('WRECKAGE STILL ON SEA BED. ONLY THE CARGO OF COPPER SALVED.',
                  'NOT FOUND DURING EXTENSIVE SEARCH SEPT/OCT 1985.'):
        assert quote in record.surveying_details
    f=page(3,'ARCHIVE   /   1953–1986','Why the identification is still open',
           'The salvage records disagree about where the copper was recovered.')
    txt(f,.05,.67,'Distance from the unnamed wreck to each reported position',14,INK,FACE,'bold')
    a=f.add_axes([.255,.362,.643,.259])
    a.set_xlim(0,20.2)
    a.set_ylim(-.45,3.5)
    a.axis('off')
    for v in np.arange(0,21,5):
        a.axvline(v,color=RULE if v else MUTE,lw=.9)
        a.text(v,3.65,f'{v} km',ha='center',va='bottom',fontsize=10.5,color=MUTE)
    for i,(lab,v) in enumerate(zip(['1953   Salvage','1969   Account','1983   Report','1985   Revision'],dist)):
        y=3-i
        c=RED if i==1 else SEA
        a.text(-.8,y,lab,fontsize=12,va='center',ha='right',color=INK)
        a.plot([0,v],[y,y],color=c,lw=2.2)
        a.scatter(v,y,s=70,c=c,zorder=4)
        a.text(v+.52,y,f'{v:.2f} km',color=c,fontsize=12,va='center',ha='left',weight='bold',bbox=dict(facecolor=PAPER,edgecolor='none',pad=1.5))
    line(f,.05,.327,.95,.327)
    txt(f,.05,.265,'1969',12,SEA,MONO)
    txt(f,.05,.182,'1986',12,SEA,MONO)
    txt(f,.126,.265,'“WRECKAGE STILL ON SEA BED. ONLY THE CARGO OF COPPER SALVED.”',13.4,INK,MONO)
    txt(f,.126,.182,'“NOT FOUND DURING EXTENSIVE SEARCH SEPT/OCT 1985.”',13.4,INK,MONO)
    txt(f,.126,.13,'The 1983 entry cites a position measured in 1952. The quotations are transcribed from the survey notes.',10.7,MUTE)
    finish(f,'vedamore-archive.png','Source   UK Hydrographic Office, Vedamore survey history. Distances calculated from the reported positions to the INFOMAR site.')

if __name__=='__main__':
    OUT.mkdir(exist_ok=True)
    images()
    bearings()
    salvage()
