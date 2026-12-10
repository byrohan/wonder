"""Download title-page or specification-page facsimiles via the DPMA public viewer."""
import argparse
from html.parser import HTMLParser
from pathlib import Path
import re
from urllib.parse import urljoin, urlsplit, parse_qs, urlencode
import subprocess
import tempfile
import time

BASE = 'https://depatisnet.dpma.de'


class Frames(HTMLParser):
    def __init__(self):
        super().__init__()
        self.sources = []

    def handle_starttag(self, tag, attrs):
        if tag == 'iframe':
            self.sources.append(dict(attrs)['src'])


def frame(body):
    p = Frames()
    p.feed(body.decode('utf-8', 'replace'))
    if len(p.sources) != 1:
        raise ValueError('Expected one frame in the public patent viewer.')
    return urljoin(BASE, p.sources[0])


def download(doc, page, cache):
    if not re.fullmatch('[A-Z]{2}[0-9]{12}[A-Z][0-9]?', doc) or page < 1:
        raise ValueError('Expected DPMA document number and positive page')
    cache.mkdir(parents=True, exist_ok=True)
    output = cache / f'{doc}-p{page}.pdf'
    if output.is_file() and output.read_bytes().startswith(b'%PDF-'):
        print(output)
        return
    query = urlencode(dict(action='pdf', docid=doc, pdfpage=page))
    with tempfile.TemporaryDirectory(dir=cache) as session:
        cookies = str(Path(session) / 'cookies')
        def get(url):
            if urlsplit(url).hostname != urlsplit(BASE).hostname:
                raise ValueError('Unexpected viewer host')
            time.sleep(1)
            command = ['curl', '-fsSL', '--max-time', '45',
                       '--cookie-jar', cookies, '--cookie', cookies, url]
            return subprocess.run(command, check=True, stdout=subprocess.PIPE).stdout

        landing = get(f'{BASE}/DepatisNet/depatisnet?{query}')
        menu = get(frame(landing))
        target = parse_qs(urlsplit(frame(menu)).query)['file'][0]
        content = get(target)
        if not content.startswith(b'%PDF-'):
            raise ValueError('Viewer did not return the requested PDF page')
        output.write_bytes(content)
    print(output)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('docs', nargs='+')
    ap.add_argument('--page', type=int, default=1)
    ap.add_argument('--cache', type=Path, default=Path('.cache'))
    args = ap.parse_args()
    for doc in args.docs:
        download(doc, args.page, args.cache)
