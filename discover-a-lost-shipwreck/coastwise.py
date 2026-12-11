"""Apply the regional procedure to the KRY and GEO nominal 2 m products."""
import re
import sys

from regional import run,report,catalog,PILOT,SURVEYS


def selection(legs):
    keys=[s for s,r in legs.items()
          if re.fullmatch(r'(KRY|GEO)\d{2}_\d{2}',s)
          and '_2m_' in r['GRID_URL'] and 'U29N' in r['GRID_URL']
          and '5m_' not in r['GRID_URL']
          and s not in set(PILOT).union(SURVEYS)]
    return sorted(keys,key=lambda s:(-int(s[3:5]),s))


if __name__=='__main__':
    keys=selection(catalog())
    if '--summary' in sys.argv:
        report(keys,'coastal')
    else:
        if not keys:
            raise ValueError('Empty survey selection')
        run(keys,suffix='coastal')
