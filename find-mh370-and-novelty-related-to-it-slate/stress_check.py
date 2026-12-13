"""Recompute the post-selection tests using the stored count tables."""
from collections import defaultdict
from swath_check import rows


def main():
    def key(q):
        return tuple(q[k] for k in ('south','offset_nm','model','depth','rms_km','law'))
    belt={}
    bysite=defaultdict(list)
    for r in rows('belt_stress'):
        assert int(r['missing'])==0
        assert int(r['stable'])<=int(r['first'])<=int(r['h06'])<=int(r['anytime'])
        bysite[r['site'],r['south'],r['offset_nm']].append(r)
        belt[key(r)]=int(r['h06'])
    assert len(belt)==104*40 and all(len(v)==40 for v in bysite.values())
    for site in ('original','between'):
        trials=[v for (s,_,_),v in bysite.items() if s==site]
        for col in ('h06','stable','anytime'):
            low=[min(int(q[col]) for q in group) for group in trials]
            print(site,col,'pass',sum(z>=.8*2048 for z in low),'/',len(low),'lowest',min(low)/2048)
    transfer=defaultdict(lambda:defaultdict(list))
    for r in rows('coherent'):
        k=key(r)
        val=int(r['distinct'])
        if r['control']=='none':assert val==belt[k]
        transfer[r['control'],float(r['factor'])][k[:2]].append(val)
    assert len(transfer)==7
    for k,b in transfer.items():
        assert len(b)==24 and all(len(x)==40 for x in b.values())
        t=[min(j) for j in b.values()]
        print(k,'passing',sum(n>=.8*2048 for n in t),'/ 24, range of minima',min(t),max(t))


if __name__=='__main__':main()
