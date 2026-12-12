"""Fast audit of the published fit and translation tables, no third-party imports."""
import csv
from pathlib import Path
from statistics import median

def read(name):
    with (Path('results')/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))

def run():
    perturb=read('perturbed')
    def worst(r):
        return max(float(r[m+'_'+k]) for m in ('glob','g12') for k in ('e','w'))
    for a in perturb:
        assert abs(float(a['worst'])-worst(a))<1e-5
    for dep in ['0','15']:
        compare=[r for r in read('translations') if r['depth']==dep]
        scores={int(r['translation_km']):float(r['best_km']) for r in compare}
        assert len(scores)==49
        wins=sum(v<scores[0] for v in scores.values())
        print(dep,'m, observed grid',scores[0],'controls with smaller miss',wins,'of 48')
        assert wins=={'0':24,'15':23}[dep]
        f=[r for r in perturb if r['depth']==dep]
        for r in f:
            if r['perturbation']=='nominal':
                print(r['example'],'G, G12',*[round(max(float(r[m+'_'+k]) for k in ('e','w')),2) for m in ('glob','g12')])
        for key in ('1km','5km','10km'):
            d=[worst(r) for r in f if r['example']=='continuous' and r['perturbation']==key]
            assert len(d)==24
            print(key,'median',round(median(d),2))
if __name__=='__main__':run()
