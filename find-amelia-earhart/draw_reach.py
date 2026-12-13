"""Visualize reachability in coordinates relative to the 337-degree line."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Patch
import shapely as shp
from shapely.affinity import affine_transform
from reachable import groups,velocity,inflated,missing,ENVELOPE
from fleet import route,DIGEST,CLOCK,REF_XY,LINE,NORMAL

DARK="#173241"
BLUE="#26779a"
TEAL="#1c8770"
ORANGE="#ac4d23"
GOLD="#f8da8d"


def local(g):
    return affine_transform(g,[*NORMAL,*LINE,-REF_XY@NORMAL,-REF_XY@LINE])


def draw(ax,g,color):
    clip=local(g).intersection(shp.box(-60,40,60,205))
    from matplotlib.path import Path
    from matplotlib.patches import PathPatch
    for poly in shp.get_parts(clip):
        if poly.geom_type!="Polygon":
            continue
        path=Path.make_compound_path(*[Path(np.asarray(q.coords)) for q in [poly.exterior,*poly.interiors]])
        ax.add_patch(PathPatch(path,facecolor=color,edgecolor=color,alpha=.28,lw=.4))


def main():
    tracks={k:route(k) for k in DIGEST}
    plt.rcParams.update({"font.size":10.3,"axes.spines.right":False,"axes.spines.top":False,
                         "axes.edgecolor":"#adc1ca","axes.labelcolor":DARK,"text.color":DARK,
                         "axes.titlecolor":DARK,"xtick.color":DARK,"ytick.color":DARK})
    fig=plt.figure(figsize=(12,7.6),facecolor="white")
    fig.text(.053,.934,"A gap in the search depends on which way the water moved",weight="bold",size=18.4)
    fig.text(.053,.886,"July 2–18, 1937   /   seven reconstructed ship routes   /   twelve Lexington search areas   /   every hour included",size=11)
    ax=fig.add_axes([.07,.19,.35,.625])
    ax.set_xlim(-53,53)
    ax.set_ylim(62,194)
    ax.set_aspect("equal")
    ax.set_xlabel("Offset perpendicular to line (NM)\nWSW   −    /    +   ENE",labelpad=9)
    ax.set_ylabel("Nautical miles toward 337° from Howland")
    ax.set_title("Possible search encounters",loc="left",weight="bold",pad=12)
    parts=groups(tracks,ENVELOPE)
    area=inflated(parts,padding=3.,swan=10.)
    draw(ax,shp.union_all([area[k] for k in DIGEST]),BLUE)
    draw(ax,shp.union_all([area[k] for k in CLOCK]),TEAL)
    ax.axvline(0,c=DARK,ls="--",lw=.8)
    ax.plot([0,0],[110,143],lw=4.5,c=ORANGE,solid_capstyle="round")
    ax.add_patch(Circle((0,131),7,facecolor=GOLD,edgecolor=ORANGE,lw=1.2))
    ax.scatter(0,131,color=ORANGE,s=19)
    for value in (110,131,143):
        ax.text(10,value,str(value)+" NM",ha="left",va="center",weight="bold",color=ORANGE)
    ax.legend(handles=[Patch(facecolor=BLUE,alpha=.40,label="Ship"),Patch(facecolor=TEAL,alpha=.40,label="Flight")],
              loc="upper right",ncol=2,framealpha=.94,fontsize=8.8,columnspacing=.9,handlelength=1.2)
    ax.tick_params(length=0,pad=6)
    ax.grid(lw=.5,color="#e1e9ea")
    ax.set_axisbelow(True)
    r=fig.add_axes([.505,.40,.44,.405])
    r.set_title("Gaps along the line under different currents",loc="left",weight="bold",pad=13)
    r.set_xlim(45,180)
    r.set_ylim(-.75,4.75)
    r.set_yticks(range(5),["Up to 0.30 kt extra","Up to 0.15 kt extra","±0.02 kt, any way","Three estimates","Printed only"])
    r.set_xlabel("Nautical miles toward 337° from Howland",labelpad=9)
    r.tick_params(length=0,pad=7)
    r.spines["left"].set_visible(False)
    for i,v in enumerate([velocity(.30),velocity(.15),velocity(shift=.02),ENVELOPE,ENVELOPE[:1]]):
        g=shp.union_all(list(inflated(groups(tracks,v),padding=3.,swan=10.).values()))
        r.barh(i,width=140,left=43,height=.5,color="#cde0e6")
        intervals=missing(g,0.,45,180)
        for a,b in intervals:
            r.barh(i,width=b-a,left=a,height=.5,color=ORANGE)
            if b-a>18:
                r.text((a+b)/2,i,f"{a:.0f}–{b:.0f}",ha="center",va="center",color="white",fontsize=9,weight="bold")
            else:
                r.text(a-2 if b>165 else b+2,i,f"{a:.0f}–{b:.0f}",ha="right" if b>165 else "left",va="center",fontsize=9,weight="bold",color=ORANGE)
        if not intervals:
            r.text(112,i,"No remaining gap in this range",ha="center",va="center",size=9)
    r.axvline(131,c=DARK,lw=.85,ls=":",alpha=.35)
    fig.text(.505,.297,"Orange intervals fall outside all modeled search areas.",color=ORANGE,weight="bold",size=10)
    fig.text(.505,.253,"The circle marks a 7 NM radius around the 131 NM test point.",size=10)
    fig.text(.505,.213,"Extra drift is toward 300° unless indicated. The range of",size=10)
    fig.text(.505,.182,"three current estimates allows changes at any time.",size=10)
    fig.text(.053,.067,"Uses 7 NM ship reach plus 3 NM margin (10 for Swan), and 3 NM around every flight. Chart plane with 60 NM per degree.",size=9.6)
    fig.text(.053,.036,"A test of search geometry only. It cannot establish a crash position, flotation or actual drift. Sources • Jacobson, RG 38 and RG 181",size=9.3)
    fig.savefig("reach.png",dpi=163)
    plt.close(fig)


if __name__=="__main__":
    main()
