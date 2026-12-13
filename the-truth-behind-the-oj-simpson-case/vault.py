"""Public case scans. Offline by default, with opt-in serial fetching."""
from pathlib import Path
from urllib.parse import quote
import argparse, hashlib, json, os, subprocess, time

ROOT = Path(os.environ.get('VAULT_CACHE','.cache/vault'))
IA = 'https://archive.org/download/oj-simpson-fbi-files/'
FBI = 'https://vault.fbi.gov/orenthal-james-simpson-oj-simpson/'
SOURCES = json.loads(Path(__file__).with_name('vault-sources.json').read_text())

def mirror(part):
    final = ' -Final' if part == '09' else ''
    return IA + quote('OJ FBI files/Orenthal James Simpson -OJ Simpson- Part '+part+final+'.pdf')

def source(part, page):
    slug = 'orenthal-james-simpson-oj-simpson-part-'+part+('-final' if part == '09' else '')
    return FBI+slug+'/at_download/file#page='+str(page)

def checksum(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()

def verify_files(parts, download=False):
    result = {}
    used_network = False
    for k in parts:
        row = SOURCES[k]
        path = ROOT/(k+'.pdf')
        if not path.is_file() and download:
            ROOT.mkdir(exist_ok=True, parents=True)
            if used_network:
                time.sleep(12)
            partial = path.with_suffix('.partial')
            subprocess.run(['curl','--proto','=https','--proto-redir','=https',
                '-fsSL','--max-time','900','--max-filesize',str(row['bytes']),
                '--limit-rate','3M','-o',str(partial),mirror(k)],check=True)
            if checksum(partial)!=row['sha256']:
                raise ValueError(f'Check changed bytes for {k} before continuing')
            partial.replace(path)
            used_network=True
        if path.is_file():
            if checksum(path)!=row['sha256']:
                raise ValueError(f'Unexpected bytes for {k}')
            result[k] = 'verified'
        else:
            result[k] = 'not cached'
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('part',nargs='+',choices=list(SOURCES))
    p.add_argument('--download',action='store_true')
    args=p.parse_args()
    print(json.dumps(verify_files(args.part,args.download),indent=2))
