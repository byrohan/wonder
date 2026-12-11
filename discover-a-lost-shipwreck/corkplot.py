"""Location-free diagnostic for the Cork return."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from soundings import CACHE, surface


def main():
    z,_=surface(np.load(CACHE/'cork-points.npy'),2)
    d=pd.read_csv(CACHE/'line-comparison.csv')
    a=d[d.target].iloc[0]
    controls=d[~d.target]
    ink='#133747'
    plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,
                         'xtick.color':ink,'ytick.color':ink,'font.size':10})
    fig=plt.figure(figsize=(11,5.9),facecolor='#f7faf9')
    fig.text(.054,.913,'Cork  |  A raised feature with an unusually strong echo',
             fontsize=19,fontweight='bold')
    fig.text(.054,.853,'2013 Celtic Voyager survey     /     One pass with two sonar heads     /     Identity unresolved',
             fontsize=11)
    ax=fig.add_axes([.054,.172,.328,.61])
    im=ax.imshow(z,origin='lower',extent=(-120,120,-120,120),cmap='viridis',
                 vmin=-.4,vmax=4.2,interpolation='nearest')
    ax.set(xlim=(-62,62),ylim=(-62,62))
    ax.axis('off')
    ax.plot([-54,-34],[-53,-53],lw=3,color='white')
    ax.text(-44,-49,'20 m',color='white',ha='center')
    c=fig.colorbar(im,cax=fig.add_axes([.399,.173,.012,.608]),ticks=range(5))
    c.outline.set_visible(False)
    c.set_label('Height above local bed (m)')
    ax=fig.add_axes([.555,.187,.405,.583],facecolor='#f7faf9')
    ax.set_axisbelow(True)
    ax.grid(color='#dae4e4')
    ax.spines[:].set_visible(False)
    ax.scatter(controls.depth_median,controls.intensity_median,color='#377988',
               s=30,alpha=.68,edgecolor='white',linewidth=.5,label='100 other sections')
    ax.scatter(a.depth_median,a.intensity_median,color='#cc4725',s=95,zorder=3)
    ax.annotate('Cork',xy=(a.depth_median,a.intensity_median),xytext=(12,-4),
                textcoords='offset points',color='#b43c1d',fontweight='bold')
    ax.set(xlabel='Median relief contrast (m)',ylabel='Median backscatter contrast (grid units)',
           ylim=(min(-1,d.intensity_median.min()-.5),8.8))
    ax.legend(loc='lower right',frameon=False)
    fig.text(.054,.045,'Left   Median sounding heights in 2 m cells.   Right   Matched 120 m sections sampled from published grids along the same line.',fontsize=10)
    fig.savefig('results/cork.png',dpi=170)
    plt.close(fig)


if __name__=='__main__':
    main()
