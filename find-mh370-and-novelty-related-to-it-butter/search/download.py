"""Bounded, cached downloads for public observations. Accounts for unsuccessful transfers."""
import fcntl,hashlib,json,time
from pathlib import Path
import requests
BASE=Path('cache/search')
NET=BASE/'net'
NET.mkdir(exist_ok=True,parents=True)
LEDGER=BASE/'downloads.ndjson'
# New files only. Keep plenty of headroom for the existing project and outputs.
CEILING=2_000_000_000
def total():
    return sum(j['read'] for j in map(json.loads,LEDGER.read_text().splitlines())) if LEDGER.exists() else 0
def get(name,url,limit=2_000_000,sha=None,timeout=18,accept=None,params=None,headers=None):
    assert url.startswith('https://') and name==Path(name).name and limit>0
    dest=NET/name
    if dest.exists():
        if sha and hashlib.sha256(dest.read_bytes()).hexdigest()!=sha:raise ValueError(name)
        return dest
    h={'Accept-Encoding':'identity'}
    if accept:h['Accept']=accept
    if headers:h.update(headers)
    with LEDGER.open('a') as ledger:
        fcntl.flock(ledger.fileno(),fcntl.LOCK_EX)
        if total()+limit>CEILING:raise ValueError('Would exceed new network allowance')
        tmp=dest.with_name(dest.name+'.part')
        audit=dict(name=name,url=url,read=0)
        try:
            with requests.get(url,stream=True,timeout=(9,timeout),headers=h,params=params) as r:
                audit.update(status=r.status_code,url=r.request.url.split('?')[0],content_type=r.headers.get('Content-Type',''))
                r.raise_for_status()
                if int(r.headers.get('Content-Length')or 0)>limit:raise ValueError('Too large')
                with tmp.open('wb') as t:
                    for block in r.iter_content(65536):
                        audit['read']+=len(block)
                        if audit['read']>limit:raise ValueError('Size limit')
                        t.write(block)
                audit.update(sha=hashlib.sha256(tmp.read_bytes()).hexdigest())
                if sha and audit['sha']!=sha:raise ValueError('Changed input '+name)
                tmp.replace(dest)
        finally:
            tmp.unlink(missing_ok=True)
            ledger.write(json.dumps(audit)+'\n');ledger.flush()
    return dest
if __name__=='__main__':print('New bytes received',total())
