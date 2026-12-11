"""Rebuild only the missing survey detections, a leg at a time.

In a new cache the nominal 5 m group takes about one hour, and the entire
initial search about 75 minutes or longer, depending on network conditions.
"""
import argparse
import time

from benchmark import PILOT
from extension import SURVEYS
from fetch import CACHE,catalog
from regional import run,cohort


def rebuild(stage):
    training=list(PILOT)+SURVEYS
    training.remove('CV10_01')
    training.insert(0,'CV10_01')  # largest decompressed sheet first
    groups=[(training,'training')]
    if stage!='training':
        db=catalog()
        groups.append((cohort(db),'regional'))
    if stage=='all':
        import coastwise,shelf
        groups.extend([(coastwise.selection(db),'coastal'),(shelf.selection(db),'shelf')])
    previous=None
    for keys,group in groups:
        missing=[s for s in keys if not (CACHE/(s+'-relief.npz')).exists()
                 and not (CACHE/(s+'-'+group+'.json')).exists()]
        if not missing:
            continue
        if previous is not None:
            time.sleep(60)
        run(missing,suffix=group)
        previous=group
    missing=[s for keys,group in groups for s in keys if not (CACHE/(s+'.csv')).is_file()]
    if missing:
        print('No detections file for',missing)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=['initial','training','all'])
    rebuild(parser.parse_args().stage)
