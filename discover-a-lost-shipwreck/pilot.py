"""Rebuild the aggregate pilot table from public source archives."""
import json
import sys
import subprocess
import pandas as pd
from benchmark import PILOT
from fetch import CACHE


def summarize(surveys):
    table = pd.DataFrame(json.loads((CACHE / f'{s}-benchmark.json').read_text())
                         for s in surveys)
    print(table.to_string(index=False))
    print(table.drop(columns=['survey']).sum().round(3).to_string())
    return table


if __name__ == '__main__':
    if '--summary' not in sys.argv:
        for script in ('fetch','scan','benchmark'):
            subprocess.run([sys.executable, f'{script}.py', *PILOT], check=True)
    summarize(PILOT)
