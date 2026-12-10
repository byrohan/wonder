"""Build a local, inspectable corpus from public Google Patents records."""
import argparse
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import subprocess
import time
from urllib.parse import urlencode

BASE = 'https://patents.google.com/'
CUTOFF = '19070528'


def fetch(url, path):
    if path.is_file():
        return path.read_bytes()
    path.parent.mkdir(parents=True, exist_ok=True)
    time.sleep(0.9)
    body = subprocess.run(
        ['curl', '--fail', '--silent', '--show-error', '--location',
         '--max-time', '45', '--retry', '2', url],
        check=True, stdout=subprocess.PIPE,
    ).stdout
    temp = path.with_suffix('.part')
    temp.write_bytes(body)
    temp.replace(path)
    return body


class Description(HTMLParser):
    """Extract the actual description section, excluding machine-created definitions."""
    def __init__(self):
        super().__init__()
        self.sections = []
        self.depth = 0
        self.current = []
        self.pdf = None

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        if tag == 'meta' and a.get('name') == 'citation_pdf_url':
            self.pdf = a.get('content')
        if tag == 'div':
            if self.depth:
                self.depth += 1
            elif 'description' in a.get('class', '').split():
                self.depth = 1

    def handle_endtag(self, tag):
        if tag == 'div' and self.depth:
            self.depth -= 1
            line = ' '.join(''.join(self.current).split())
            if line:
                self.sections.append(line)
            self.current.clear()

    def handle_data(self, data):
        if self.depth:
            self.current.append(data)


def load_patent(doc, cache):
    if not re.fullmatch(r'[A-Z]{2}[A-Z0-9]+', doc):
        raise ValueError(f'Invalid publication ID {doc}')
    raw = fetch(f'{BASE}patent/{doc}/en', cache / f'{doc}.html')
    parser = Description()
    parser.feed(raw.decode())
    return parser


def us_scan(doc, cache):
    match = re.fullmatch(r'US([0-9]+)A', doc)
    if not match:
        raise ValueError('Use a historical US grant number, e.g. US871900A')
    url = 'https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/' + match[1]
    path = cache / f'{doc}.pdf'
    data = fetch(url, path)
    if not data.startswith(b'%PDF-'):
        path.unlink()
        raise ValueError('Expected the original US grant PDF')
    print(f'{doc} | {url} | {path}')


def search(term, cutoff, cache):
    docs = []
    page = 0
    while True:
        fields = {'q': term, 'before': f'priority:{cutoff}', 'num': 100}
        if page:
            fields['page'] = page
        inner = urlencode(fields, safe='/:')
        url = BASE + 'xhr/query?' + urlencode({'url':inner, 'exp':''})
        key = hashlib.sha256(url.encode()).hexdigest()[:16]
        reply = json.loads(fetch(url, cache / f'index-{key}.json'))['results']
        for cluster in reply.get('cluster', []):
            for item in cluster.get('result', []):
                docs.append(item['id'].split('/')[1])
        page += 1
        if page >= int(reply.get('total_num_pages', 0)):
            return list(dict.fromkeys(docs))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--cache', type=Path, default=Path('.cache'))
    ap.add_argument('--us-scan', action='store_true', help='Fetch the original US grant PDF directly from USPTO')
    ap.add_argument('--query', help='Search query or CPC code, grouped by patent family')
    ap.add_argument('--before', default=CUTOFF)
    ap.add_argument('--match', help='Show full source paragraphs matching this regex')
    ap.add_argument('ids', nargs='*')
    args = ap.parse_args()
    docs = args.ids.copy()
    if args.query:
        docs.extend(search(args.query, args.before, args.cache))
    if not docs:
        ap.exit(1, 'No publication IDs supplied or returned.\n')
    pat = re.compile(args.match, re.I) if args.match else None
    for doc in dict.fromkeys(docs):
        if args.us_scan:
            us_scan(doc, args.cache)
            continue
        try:
            source = load_patent(doc, args.cache)
        except subprocess.CalledProcessError:
            if not re.fullmatch(r'US[0-9]+A', doc):
                raise
            print('[Searchable HTML unavailable. Inspect the original facsimile instead.]')
            us_scan(doc, args.cache)
            continue
        print(f'\n{doc} | {BASE}patent/{doc}/en | scan {source.pdf}')
        if not source.sections:
            print('[No description in HTML. Inspect the original scan.]')
        for line in source.sections:
            if pat is None or pat.search(line):
                print(line)


if __name__ == '__main__':
    main()
