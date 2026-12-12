"""Coherent cross-track image transitions vs the interval inferred from contacts."""
from profiles import ROOT,points,np
from lines import write,envelope
from contacts import pos,SITES
from grid import RESULTS
def phase(z,period=1700):return np.angle(z)*period/(2*np.pi)
def phasors(data,window=5100,period=1700,channel=2):
    # Absolute offset origin for each profile is n*1700-4350 m.
    # At 1700 m that integer n cannot influence phase.
    x=np.arange(-5500,5505,5)
    keep=(x>=-window)&(x<window)
    f=np.exp(2j*np.pi*x[keep]/period)
    v=data[:,:,channel,:][:,:,keep]
    z=(v-np.nanmean(v,axis=2,keepdims=True))/np.nanstd(v,axis=2,keepdims=True)
    return np.nanmean(z*f,axis=2)
def analyse():
    d=np.load(ROOT/'profiles.npz')
    keys=list(d.files)
    assert keys[-1]=='0'
    data=np.stack([d[k] for k in keys])
    assert data.shape==(9,14,4,2201)
    nums=np.array([p['number'] for p in points()]+[22])
    rows=[]
    for win in (3400,4250,5100):
        for ch,name in [(2,'transitions'),(0,'median'),(1,'roughness')]:
            z=phasors(data,window=win,channel=ch)
            for sl,part in [(slice(None),'all'),(slice(None,7),'southwest'),(slice(7,None),'northeast')]:
                u=z[:,sl].mean(axis=1)
                for i in range(len(u)):
                    others=np.delete(u[:-1],i) if i<8 else u[:-1]
                    ref=others.mean()
                    rows.append(dict(width_m=2*win,measure=name,half=part,point_id=keys[i],
                       strength=round(abs(u[i]),6),phase_m=round(phase(u[i]),3),offset_m=round(phase(u[i])+nums[i]*1700-4350,3),
                       ref_phase_m=round(phase(ref),3),discrepancy_m=round(phase(u[i]/ref),3)))
    write('phase',rows)
    for r in rows:
        if r['point_id']=='0' and (r['measure']=='transitions' or r['half']=='all'):
            print(r['width_m'],r['measure'],r['half'],r['phase_m'],r['ref_phase_m'],r['discrepancy_m'])
    z=phasors(data).mean(axis=1)
    print('cross-check',np.round(phase(z),2),np.round(abs(z),3))
    print('held out NW discrepancies',[r['discrepancy_m'] for r in rows if r['measure']=='transitions' and r['half']=='all' and r['width_m']==10200])
    # Evaluate coherence independent of R4 across the eight control stations.
    w=np.arange(1400,2101,5)
    resp=[]
    for p in w:
        u=phasors(data,period=p).mean(axis=1)*np.exp(2j*np.pi*(nums*1700-4350)/p)
        resp.append(dict(period_m=p,control_strength=round(abs(u[:-1].mean()),7),south_strength=round(abs(u[-1]),7),displacement_m=round(phase(u[-1]/u[:-1].mean(),p),2)))
    write('phase_spectrum',resp)
    for k in ('control_strength','south_strength'): print(k,max(resp,key=lambda x:x[k]))
    print('candidate transition centres',np.round((np.arange(21,24)*1700-4350+phase(z[-1])),2),'vs R4',pos(SITES[7]))
if __name__=='__main__':analyse()
