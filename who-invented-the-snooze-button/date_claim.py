"""Date the June 8 claim on the English Wikipedia page '1956 in science'."""
import argparse
import hashlib
import json
from pathlib import Path
from urllib.parse import urlencode
from patents import fetch

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument('--title', default='1956 in science')
ap.add_argument('--since', help='Start timestamp for a bounded search')
args = ap.parse_args()
query = dict(action='query', prop='revisions', titles=args.title, rvdir='newer',
             rvprop='ids|timestamp|content', rvslots='main', rvlimit=50, format='json', formatversion=2)
if args.since:
    query['rvstart'] = args.since
previous = None
while True:
    url = 'https://en.wikipedia.org/w/api.php?' + urlencode(query)
    key = hashlib.sha256(url.encode()).hexdigest()[:16]
    obj = json.loads(fetch(url, Path('.cache') / f'wiki-{key}.json'))
    for rev in obj['query']['pages'][0]['revisions']:
        lines = rev['slots']['main'].get('content', '').splitlines()
        hits = [line for line in lines if 'snooz' in line.lower()]
        if hits:
            print(f"First visible revision with 'snooz' in search window: {rev['timestamp']}")
            print('https://en.wikipedia.org/w/index.php?oldid='+str(rev['revid']))
            if previous:
                print('Previous revision: https://en.wikipedia.org/w/index.php?oldid='+str(previous))
            print(*hits, sep='\n')
            raise SystemExit(0)
        previous = rev['revid']
    if 'continue' not in obj:
        print('No match')
        break
    query.update(obj['continue'])
