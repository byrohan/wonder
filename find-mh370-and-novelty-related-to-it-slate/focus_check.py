"""Offline audit of the R4 contrast and March 19 inferred-axis test."""
from swath_check import rows
from collections import defaultdict
from math import hypot
from statistics import median


def key(q):
    return q['model'],int(q['depth']),float(q['rms_km']),q['law']


def main():
    groups=defaultdict(list)
    for r in rows('focus'):
        assert int(r['missing'])==0 and int(r['n'])==4096
        h,m,d=map(int,(r['h06'],r['march19'],r['days06']))
        assert int(r['stable'])<=int(r['first'])<=h<=int(r['anytime'])
        assert max(m,int(r['without19']))<=h<=m+int(r['without19'])
        if r['site']=='R4S':
            assert int(r['march18'])+m==d
        if r['site']=='R4N' and r['radius_km']=='0':
            assert sum(int(r[f'd{j}']) for j in range(21,26))==d
        groups[r['site']].append(r)
    for site,g in groups.items():
        t=[r for r in g if float(r['radius_km'])==0]
        assert len(t)==40
        ranges={k:(min(int(r[k]) for r in t),max(int(r[k]) for r in t)) for k in ('h06','repeat','without19')}
        print(site,ranges)
        if site in ('R4N','R4S'):
            x={key(r):int(r['h06']) for r in t}
            for rad in (2,10,25):
                y=[abs(int(r['h06'])-x[key(r)]) for r in g if float(r['radius_km'])==rad]
                assert len(y)==320
                print(rad,'km, median and max absolute change (pp)',100*median(y)/4096,100*max(y)/4096)
    caps=list(rows('march_caps'))
    assert len(caps)==13
    gaps=[hypot(float(x['u'])-float(y['u']),float(x['v'])-float(y['v'])) for x,y in zip(caps[:6],caps[1:7])]
    assert min(gaps)>74 and max(gaps)<74.2
    print('NE spacings',min(gaps),max(gaps))
    trials=[r for r in rows('march_axes') if r['axis']=='edge' and int(r['shift_km'])==0]
    assert len(trials)==40 and sum(int(r['west_of_top']) for r in trials)==0
    hours=defaultdict(list)
    for h in rows('march_hours'):hours[key(h)].append(h)
    for r in trials:
        a=hours[key(r)]
        assert len(a)==13
        assert int(a[6]['inside'])==int(r['inside'])
        for cut in ['1','2','5','10']:
            x=[int(q['within'+cut]) for q in a]
            assert x[6]==int(r['at6_'+cut])
            assert max(x)<=int(r['any_'+cut])<=sum(x)
            assert int(r['all_'+cut])<=min(x)
    q=[int(r['at6_5']) for r in trials if int(r['inside'])==4096]
    print('Cases with all 4096 inside, counts within 5 km at 06 UTC',q)
    assert sorted(q)==[0,10,17,50,155,1253]


if __name__=='__main__':main()
