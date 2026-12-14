"""Write event tables and a two-panel transit audit for the two initial leads."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from physical import *
from matplotlib.ticker import MaxNLocator
ART=Path('evidence')
ART.mkdir(exist_ok=True)
INK='#122d45';TEAL='#007b72';AMBER='#bd571e';SLATE='#516579'
def evidence(k):
    trial=lead(k)
    info,events,data=fit(k,trial)
    t,y,w,n,model=data.T
    val=blocks(events[:,2])[1]
    if k==10657406:val[:]=False
    with (ART/f'{k}-events.csv').open('w') as f:
        wr=csv.writer(f,lineterminator='\n')
        wr.writerow(['cycle','quarter','predicted_BKJD','depth_ppm','formal_error_ppm','block_at_center'])
        for (num,q,e,dp,err),flag in zip(events,val):
            wr.writerow([int(num),int(q),round(e,7),round(dp,2),round(err,2),'full' if k==10657406 else 'reserved' if flag else 'discovery'])
    fig,(ax,bx)=plt.subplots(1,2,figsize=(12,5),gridspec_kw={'width_ratios':[1,1.25]})
    fig.subplots_adjust(left=.084,right=.966,bottom=.225,top=.755,wspace=.26)
    for a in (ax,bx):
        a.tick_params(colors=SLATE,labelsize=9,length=0,pad=6)
        a.spines[:].set_visible(False)
        a.grid(axis='y',color='#dfe7eb',lw=.7)
        a.set_axisbelow(True)
        a.axhline(0,color='#8ca1af',lw=.9)
        a.yaxis.set_major_locator(MaxNLocator(6))
    d=info['duration']
    grid=np.linspace(-1.8*d,1.8*d,29)
    for lo,hi in zip(grid[:-1],grid[1:]):
        use=(t>=lo)&(t<hi)
        if not np.any(use):continue
        avg=np.average(y[use],weights=w[use]**-2)
        error=np.sqrt(1./np.sum(w[use]**-2))
        ax.errorbar(12*(lo+hi),avg,yerr=error,fmt='o',ms=4,color=INK,elinewidth=1,capsize=1.6)
    x=np.linspace(-1.8*d,1.8*d,500)
    ax.plot(x*24,-shape(x,d)*info['depth'],color=TEAL,lw=2.5)
    ax.set_xlabel('Hours from fitted transit center',color=INK,labelpad=9)
    ax.set_ylabel('Relative brightness (ppm)',color=INK,labelpad=6)
    ax.set_title('Folded light curve',loc='left',fontsize=12,color=INK,fontweight='bold',pad=10)
    dense=len(events)>100
    if dense:
        # Combine many weak events within each quarter, keeping the two subsets separate.
        data=[]
        for q in np.unique(events[:,1]):
            for flag in (False,True):
                sub=events[(events[:,1]==q)&(val==flag)]
                if not len(sub):continue
                wt=sub[:,4]**-2
                data.append((flag,q,np.average(sub[:,2],weights=wt),np.average(sub[:,3],weights=wt),1./np.sqrt(wt.sum())))
        events=np.array(data);val=events[:,0].astype(bool)
    for flag,color,label in [(False,INK,'Discovery'),(True,AMBER,'Reserved')]:
        use=val==flag
        if k==10657406 and flag:continue
        if k==10657406:label='Full mission'
        bx.errorbar(events[use,2],events[use,3],yerr=events[use,4],fmt='o',ms=4,color=color,lw=1,capsize=2,label=label)
    bx.axhline(info['depth'],color=TEAL,lw=1.6,ls='--')
    bx.legend(frameon=False,ncol=2,fontsize=9,loc='upper left',bbox_to_anchor=(.45,1.135))
    bx.set_title('Quarterly means' if dense else 'Individual events',loc='left',fontsize=12,color=INK,fontweight='bold',pad=10)
    bx.set_ylabel('Depth (ppm)',color=INK,labelpad=6)
    bx.set_xlabel('Kepler time (BJD − 2,454,833)',color=INK,labelpad=9)
    bx.xaxis.set_major_locator(MaxNLocator(6))
    name={9718066:'Kepler-378',6021193:'Kepler-363',8280511:'Kepler-271',10130039:'Kepler-334',10657406:'Kepler-969'}[k]
    fig.text(.036,.92,f'{name}   /   {info["period"]:.5f}-day signal',fontsize=19,color=INK,fontweight='bold')
    fig.text(.037,.86,f'KIC {k}     •     {info["n"]} measured events     •     {info["depth"]:.0f} ± {info["se"][3]:.0f} ppm     •     {d*24:.2f} hours',color=SLATE,fontsize=11)
    fig.text(.037,.047,'Kepler quarterly PDCSAP photometry. The final fit uses both sets of blocks. Error bars show formal uncertainties. Planetary origin remains unverified.',color=SLATE,fontsize=9)
    if k==10657406:fig.texts[-1].set_text('Kepler PDCSAP photometry. All blocks contributed to selection. The fitted width is shorter than one exposure. Planetary origin remains unverified.')
    fig.savefig(ART/f'{k}.png',dpi=155)
    plt.close(fig)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('ids',nargs='*',type=int)
    for k in ap.parse_args().ids or SEEDS:evidence(k)
