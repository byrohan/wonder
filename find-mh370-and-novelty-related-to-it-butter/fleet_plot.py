from quantify import *
import matplotlib.pyplot as plt
import matplotlib.ticker as mt
def chart():
    plt.rcParams.update({'font.size':10,'text.color':'#152c40','axes.labelcolor':'#152c40','axes.spines.right':False,'axes.spines.top':False,'axes.spines.left':False,'axes.spines.bottom':False})
    fig=plt.figure(figsize=(12.4,7.5),facecolor='#f8faf9')
    axes=[fig.add_axes(r,facecolor='#f8faf9') for r in [[.08,.40,.39,.41],[.56,.40,.4,.41],[.08,.105,.88,.14]]]
    blue,red,navy='#007d82','#b3381d','#19344a'
    fig.text(.05,.932,'Where the drift and temperature tests disagree',fontsize=22,fontweight='bold')
    fig.text(.05,.886,'Model arrivals within 200 km of northeast Réunion on 29 July 2015   /   154-day shell chronology',fontsize=12)
    ax=axes[0]
    _,z=readnear(file('nominal'),200)
    t=z['T'][:,39:57]-z['T'][:,39,None]
    x=np.arange(t.shape[1])
    for a in axes:
        a.set_axisbelow(True);a.grid(axis='y',color='#dce6e7')
    for q,color in [(1,'#dce9eb'),(10,'#aed6d5')]:
        l,h=np.percentile(t,[q,100-q],axis=0)
        ax.fill_between(x,l,h,color=color,label='Central '+str(100-2*q)+'%')
    ax.plot(x,np.median(t,axis=0),color=blue,lw=2.5,label='Median path change')
    day,c,d=target()
    j=day<=17
    ax.plot(day[j],c[j]-c[0],'o-',color=red,ms=4,label='Shell reconstruction')
    ax.set_title('A   First 17 days, nominal model',loc='left',weight='bold',pad=13)
    ax.set(ylabel='Change from 25 February (°C)',xlim=(0,17),ylim=(-4.3,3.25),xlabel='Days since 25 February 2015')
    ax.set_xticks([0,3,6,9,12,15])
    ax.legend(loc='lower left',fontsize=8,frameon=False)
    ax=axes[1]; labels=['28–31','31–34','34–37','37–40']
    a=pd.read_csv('results/fleet_counts.csv').query('km==200')
    r=pd.read_csv('results/fleet_ranking.csv').query('top_pct==5 and age==154 and metric=="knots"')
    i=np.arange(4)
    for j,(s,title) in enumerate([(a,'All arrivals'),(r,'Closest 5% to shell')]):
        v=s[BANDS].to_numpy()
        v=v/v.sum(axis=1,keepdims=True)*100
        y=v[s.model=='nominal'][0]
        ax.bar(i+(j-.5)*.36,y,width=.32,color=[navy,blue][j],label=title)
        for k,val in enumerate(y):ax.text(k+(j-.5)*.36,val+.7,f'{val:.0f}%',size=9,ha='center')
    ax.set_xticks(i,labels)
    ax.set_title('B   Launch sector, nominal model',loc='left',weight='bold',pad=13)
    ax.set(ylabel='Share within group (%)',ylim=(0,47),xlabel='Launch band along reference arc (°S)')
    ax.legend(loc='upper center',ncol=2,fontsize=8.5,frameon=False)
    ax=axes[2]
    df=pd.read_csv('results/path_separation.csv')
    for sub,c in [(4,'#95a2a9'),(8,navy),(16,blue)]:
        b=df[df.sub_fine==sub]
        ax.plot(b.day,b.km50,'o-',color=c,lw=1.8,ms=4,label=f'{24/(sub//2):g} h vs {24/sub:g} h')
    ax.set(xlim=(0,509),ylim=(-50,1330),xlabel='Elapsed days since launch on 8 March 2014',ylabel='Median km')
    ax.set_title('C   Separation of paired simulations after changing the time step',loc='left',weight='bold',pad=9)
    ax.legend(frameon=False,ncol=3,loc='upper left')
    fig.text(.05,.014,'Simulated motion only. Sector shares depend on launch weights. Inputs include Copernicus Marine, NOAA PSL and Herbert V4.',fontsize=9)
    fig.savefig('results/fleet.png',dpi=150)
if __name__=='__main__':chart()
