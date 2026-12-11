"""Use the same detector on remaining Keary and Mallet nominal 5 m products."""
import re
import sys

from regional import run,report,catalog,PILOT,SURVEYS


def selection(legs):
    keys=[s for s,r in legs.items()
          if re.fullmatch(r'(KRY|MAL)\d{2}_\d{2}',s)
          and '_5m_' in r['GRID_URL'] and 'U29N' in r['GRID_URL']
          and '_2m_' not in r['GRID_URL']
          and s not in set(PILOT).union(SURVEYS)]
    return sorted(keys,key=lambda s:(-int(s[3:5]),s))


if __name__=='__main__':
    keys=selection(catalog())
    if '--summary' in sys.argv:
        report(keys,'shelf')
    else:
        if not keys:
            raise ValueError('Empty survey selection')
        run(keys,suffix='shelf')
