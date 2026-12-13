"""Test for a continuous chain in 1935-39 deck 216 pressure matches.
Usage: python3 voyage_chain.py. Stores monthly downloads under OCEAN_ROOT.
Stdlib only. See VOYAGES.md for assumptions and limitations.
"""
from collections import defaultdict, namedtuple, Counter
from datetime import datetime, timedelta
from math import radians, cos, sin, asin, sqrt
import gzip
import hashlib
import os
from pathlib import Path
from statistics import median
import subprocess
import time

ROOT = Path(os.environ.get('OCEAN_ROOT', 'sources'))
NOAA = 'https://www.ncei.noaa.gov/data/international-comprehensive-ocean-atmosphere/v3/archive/final-untrim/'
Card = namedtuple('Card', 'stamp lon lat offset uid raw')
Pair = namedtuple('Pair', 'a b error start end gap')


def reports():
    ROOT.mkdir(parents=True, exist_ok=True)
    for line in Path('metform.sha256').read_text().splitlines():
        sha, month, file = line.split()
        p = ROOT/file
        if not p.exists():
            time.sleep(1.5)
            url = NOAA+'IMMA1_R3.1.0_'+month+'.gz'
            part = p.with_suffix('.part')
            subprocess.run(['curl','--proto','=https','--proto-redir','=https','--retry','2',
                            '--max-time','150','-fsSL',url,'-o',str(part)],check=True)
            if hashlib.sha256(part.read_bytes()).hexdigest()!=sha:
                raise ValueError(url)
            part.replace(p)
        assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
        with gzip.open(p,'rb') as stream:
            for row in stream:
                if row[118:124]==b'216 93':
                    yield row


def offset(k,lat):
    def h(z):
        return z+10000 if z<500 else z
    try:
        p = h(int(k[42:46]))
        q = h(int(k[49:53]))
        t = int(k[46:49])
    except ValueError:
        return None
    if not (9500<=min(p,q)<=max(p,q)<=10500 and abs(p-q)<200 and 250<t<325):
        return None
    return .1*(q-p*(1-.00264*cos(2*radians(lat))-.000163*(t-273.15)))


def index():
    cards = defaultdict(list)
    n = 0
    for row in reports():
        n += 1
        k = row[205:].decode('latin1').rstrip().ljust(99)
        if k[0]!='2' or not k[1:6].isdigit():
            continue
        try:
            if k[22] not in 'NS' or k[28] not in 'EW':
                continue
            lat = (int(k[18:20])+int(k[20:22])/60)*(1 if k[22]=='N' else -1)
            lon = (int(k[23:26])+int(k[26:28])/60)*(1 if k[28]=='E' else -1)
            if abs(lat)>90 or abs(lon)>180 or int(k[16:18])>24:
                continue
            dt = datetime(1900+int(k[7:9]),int(k[9:11]),int(k[11:13]))+timedelta(hours=int(k[16:18]))
            if dt.year not in range(1935,1940):
                continue
        except ValueError:
            continue
        cards[k[1:7]].append(Card(dt,lon,lat,offset(k,lat),row[177:183].decode(),k))
    for v in cards.values():
        v.sort()
    print('Reports screened',n,'folios',len(cards))
    return cards


def candidates(cards):
    m = {}
    for key,group in cards.items():
        v = [x.offset for x in group if x.offset is not None]
        if len(v)>=10:
            m[key] = median(v)
    print('Qualifying legs',len(m),'July reference',m['37914 '],m['37914A'])
    pairs = []
    for a in sorted(m):
        if a[-1]!=' ':
            continue
        for b in (a[:5]+'A',f'{int(a[:5])+1:05} '):
            if b not in m:
                continue
            gap = (cards[b][0].stamp-cards[a][-1].stamp).total_seconds()/3600
            err = max(abs(m[a]-m['37914 ']),abs(m[b]-m['37914A']))
            pairs.append(Pair(a,b,err,cards[a][0],cards[b][-1],gap))
    return m,pairs


def nm(p,q):
    s = sin(radians(p.lat-q.lat)/2)**2 + cos(radians(p.lat))*cos(radians(q.lat))*sin(radians(p.lon-q.lon)/2)**2
    return 2*60*asin(sqrt(min(s,1)))/radians(1)


def chains(survivors, days, cap):
    """Longest chronologically connected path to each vertex of a DAG."""
    best = {}
    for x in sorted(survivors,key=lambda z:z.start.stamp):
        seq = []
        for y,path in best.items():
            gap = (x.start.stamp-y.end.stamp).total_seconds()/3600
            if 0<gap<=24*days and nm(y.end,x.start)<=cap*gap and len(path)>len(seq):
                seq = path
        best[x] = seq+[x]
    return sorted(best.values(),key=len,reverse=True)


def test(pairs, m, cards):
    print('Candidate pairs',len(pairs),'A vs consecutive',Counter(p.b[-1] for p in pairs))
    for tol in (.05,.10,.15,.20):
        pool = [p for p in pairs if p.error<=tol]
        ordered = [p for p in pool if 0<p.gap<=14*24]
        viable = [p for p in ordered if nm(cards[p.a][-1],cards[p.b][0])<=13*p.gap]
        print('Tolerance',tol,'matches',len(pool),'ordered 14d',len(ordered),'bridge <=13kt',len(viable))
        for days in (14,21,30,45):
            paths = chains(viable,days,13)
            longest = paths[0]
            alt = [p for p in viable if p not in longest]
            print('  span',days,'days',len(longest),'chain',','.join(p.a.strip() for p in longest),
                  'longest disjoint',len(chains(alt,days,13)[0]) if alt else 0)
        if tol==.10:
            for p in sorted(viable,key=lambda e:e.start.stamp):
                print(' ',p.a,p.b,'%5.3f %5.3f'%(m[p.a],m[p.b]),'%4dh'%p.gap,
                      p.start.uid,p.start.raw[7:35],p.end.uid,p.end.raw[7:35])
            for k in ['39294 ','39295 ']:
                for x in (cards[k][0],cards[k][-1]):
                    print('Jan-Feb endpoints',x.uid,x.raw[:35])
            for key in ('37914 ','38183 ','38398 ','38615 '):
                print('Near Nauru',key)
                for x in cards[key][-4:]:
                    print(x.uid,x.raw[:35])
    # Does the timing alone pick out the same vessels?
    pool = [p for p in pairs if 0<p.gap<=14*24 and nm(cards[p.a][-1],cards[p.b][0])<=13*p.gap]
    print('All chronologically feasible',len(pool),'before pressure filter')


def benchmark(pairs,m,cards):
    """Every feasible pair, in turn, becomes a reference instead of July."""
    nodes = sorted([p for p in pairs if 0<p.gap<=336 and
                    nm(cards[p.a][-1],cards[p.b][0])<=13*p.gap],key=lambda p:p.start.stamp)
    for days,limit in ((14,1e6),(21,1e6),(21,500),(21,250),(21,100)):
        fwd = [[] for _ in nodes]
        rev = [[] for _ in nodes]
        for i,x in enumerate(nodes):
            for j in range(i+1,len(nodes)):
                y = nodes[j]
                t = (y.start.stamp-x.end.stamp).total_seconds()/3600
                if t>days*24:
                    break
                if t>0 and nm(x.end,y.start)<=min(limit,13*t):
                    fwd[i].append(j)
                    rev[j].append(i)
        for tol in (.05,.10,.15,.20):
            histogram = Counter()
            lengths = {}
            for i,p in enumerate(nodes):
                # Use the same reference at every step (no chaining of drifting templates).
                def span(edges,reverse):
                    reaching = {i:1}
                    todo = [i]
                    while todo:
                        j = todo.pop()
                        for k in edges[j]:
                            if k in reaching:
                                continue
                            y = nodes[k]
                            if max(abs(m[p.a]-m[y.a]),abs(m[p.b]-m[y.b]))<=tol:
                                reaching[k] = 1
                                todo.append(k)
                    for j in sorted(reaching,reverse=reverse):
                        for k in edges[j]:
                            if k in reaching:
                                reaching[k] = max(reaching[k],reaching[j]+1)
                    return max(reaching.values())
                length = span(fwd,False)+span(rev,True)-1
                lengths[(p.a,p.b)] = length
                histogram[length]+=1
            target = lengths['37914 ','37914A']
            other = [k[0].strip() for k,v in lengths.items() if v>=target]
            load = [v for (a,b),v in lengths.items() if .34<=m[a]-m[b]<=.74]
            print('Benchmark',days,limit,tol,'July',target,
                  'as long or longer',len(other),'among .34-.74 drops',sum(v>=target for v in load),'/',len(load))


if __name__=='__main__':
    cards = index()
    m,pairs = candidates(cards)
    test(pairs,m,cards)
    benchmark(pairs,m,cards)
