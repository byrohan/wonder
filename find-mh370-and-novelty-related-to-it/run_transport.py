"""Rebuild the conditional satellite drift or field-validation experiment."""
import argparse
import subprocess
import sys
from pathlib import Path
from datetime import timedelta
from sources import DATA,OUT,digest
import ocean
import atmosphere
from geo import write_csv

def manifest(focus):
    rows=[]
    for key in ('globcurrent','glorys','stokes','wind'):
        for path in sorted((DATA/key).glob('*.npy')):
            if focus and not '2014-03-07'<=path.name[:10]<='2014-03-24':
                continue
            rows.append(dict(product=key,subset=path.name,sha256=digest(path)))
    assert len(rows)==12*(18 if focus else 63)
    write_csv('transport_inputs.csv' if focus else 'validation_inputs.csv',rows)

def run(*args):
    subprocess.run([sys.executable,*args],check=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=['images','drifters','both'])
    p.add_argument('--cached',action='store_true',help='skip network calls for gridded data')
    args=p.parse_args()
    focus=args.mode=='images'
    if not args.cached:
        ocean.fetch(focus)
        atmosphere.fetch_surface(focus)
    if args.mode!='drifters':
        manifest(True)
        run('particles.py','--test')
        run('selection.py')
        run('robustness.py')
        run('plot_selection.py')
    if args.mode!='images':
        manifest(False)
        run('validation.py','--march8')
        run('validation.py')
        run('buoy_score.py')
