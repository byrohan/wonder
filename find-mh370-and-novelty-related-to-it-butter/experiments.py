"""Run complete experiments in stages, reusing local grids and trajectory cache."""
from fleet import run,MODELS
from forcing import currents
from atmos import clip
from quantify import convergence
import quantify, sys
def prepare(years=(2014,2015),depths=(15,0)):
    for depth in depths:currents(depth)
    for year in years:
        for name in ['sst','uwnd','vwnd']:clip(name,year)
def generate(mode):
    if mode=='main':
        prepare()
        for name in MODELS:run(name,65536)
        quantify.run('fleet_',[(name,65536,2014) for name in MODELS])
    elif mode=='step':
        prepare(depths=(15,))
        from validate_fleet import check
        check()
        for sub,centre in [(4,.5),(8,.5),(2,.5),(4,0.)]:
            for name in ['nominal','left10','left20']:run(name,8192,sub=sub,centre=centre)
        convergence()
    elif mode=='years':
        years=[2014,2012,2013,2016]
        cases=[(name,32768,year) for year in years for name in ['nominal','left10','left20']]
        for name,n,year in cases:
            if name=='nominal':prepare((year,year+1),(15,) if year==2014 else ())
            run(name,n,year,threads=5)
        quantify.run('other_',cases)
    else:raise ValueError(mode)
if __name__=='__main__':
    for mode in sys.argv[1:] or ['main','step']:generate(mode)
