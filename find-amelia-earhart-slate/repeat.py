"""Measure uncertainty in R284 square rankings induced by finite simulation."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import time
import numpy as np
from olive_core import CHART,simulate,OPTIONS,SCENARIOS

PARENT='https://raw.githubusercontent.com/byrohan/wonder/c6f26e03a651b07cfdaae32c786a917f01099bee/find-amelia-earhart-olive/out/'
SOURCES={'where_arrivals.npz':'bb7ef363f8276d08b1e3a51609dce0a11f601f2281fa5489cfabf3fc2ab13e10',
         'strength.json':'466feacd4888ffca951e64d51a6e74915fbb9f54b6b293e5712bd58bb26ef8a9',
         'where_consolidated.csv':'6ed908f80023eae69184af73699f595d7d584778ab9243a1e19e07835f19b9ac',
         'chart.jpg':'874dc1829f20a2e648dfcc510dbfdca389016fcd8776bce221fd48a6cded7068'}
ROOT=Path('sources')
RUNS=ROOT/'replicas'
FIRST=1937
N=64


def src(file):
    path=ROOT/file
    ROOT.mkdir(parents=True,exist_ok=True)
    if not path.exists():
        url=CHART if file=='chart.jpg' else PARENT+file
        tmp=path.with_suffix('.part')
        subprocess.run(['curl','--proto','=https','--proto-redir','=https','-fsSL','--retry','3',
                        '--retry-delay','10','--max-time','120','--max-filesize','5000000','-o',str(tmp),url],check=True)
        tmp.replace(path)
    if hashlib.sha256(path.read_bytes()).hexdigest()!=SOURCES[file]:raise ValueError(file+' changed')
    return path


def one(seed):
    f=json.load(src('strength.json').open())['ground_wave_3105kHz_sea']
    d=np.array(f['nm'])
    e=np.array(f['dB_uV_per_m_10W'])
    rng=np.random.default_rng(seed)
    rows=[]
    with np.load(src('where_arrivals.npz'),allow_pickle=False) as starts:
        for i,key in enumerate(SCENARIOS):
            along=starts[key.replace('/','_')].astype(float)
            assert len(along)==60000
            pos,w,end,slots,across=simulate(along,OPTIONS,rng,lambda x:np.interp(np.clip(x,d[0],d[-1]),d,e))
            keep=w>0
            rows.append(np.column_stack([pos[keep],w[keep],end[keep],slots[keep],across[keep],np.full(keep.sum(),i)]))
    return np.concatenate(rows)


def generate(count,start=FIRST):
    t=time.perf_counter()
    RUNS.mkdir(exist_ok=True,parents=True)
    for seed in range(start,start+count):
        path=RUNS/f'{seed}.npy'
        if path.is_file():continue
        data=one(seed)
        assert np.isfinite(data).all() and data[:,4].max()<=6
        temp=path.with_suffix('.part.npy')
        np.save(temp,data)
        temp.replace(path)
        print(seed,len(data),'elapsed s',round(time.perf_counter()-t,1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--count',type=int,default=N)
    p.add_argument('--start',type=int,default=FIRST)
    cfg=p.parse_args()
    generate(cfg.count,cfg.start)
