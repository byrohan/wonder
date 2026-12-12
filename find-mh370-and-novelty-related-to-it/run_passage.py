"""Reproduce the release-year experiments with the same interpreter."""
import argparse
import subprocess
import sys

def run(*args):
    subprocess.run([sys.executable,*args],check=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('experiment',choices=['annual','season','reference','all'],default='all',nargs='?')
    p.add_argument('--workers',type=int,default=3)
    p.add_argument('--packed',action='store_true',help='reuse packed history files')
    args=p.parse_args()
    run('-m','unittest','test_passage')
    if not args.packed:
        run('history.py')
        run('history.py','--level','15')
        run('ncwind.py')
        run('pack_history.py')
    if args.experiment in ('annual','all'):
        run('gdp_history.py')
        run('annual_skill.py')
        run('annual_skill.py','--audit')
    if args.experiment in ('season','all'):
        run('season.py','--workers',str(args.workers))
        run('season.py','--stage','stress','--batches','4','--workers',str(args.workers))

    if args.experiment in ('reference','all'):
        run('gdp_history.py')
        run('current_reference.py','--simulate','--workers',str(args.workers))
        run('check_reference.py')
    if args.experiment in ('season','all'):
        run('season_summary.py',*(['--reference'] if args.experiment=='all' else []))
