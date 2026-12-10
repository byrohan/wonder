"""List or download numbered leaves from an INPI historical patent's public viewer."""
import argparse
from html.parser import HTMLParser
import json
from pathlib import Path
from urllib.parse import urljoin, urlencode
from french_index import BASE
from patents import fetch


class ViewerButton(HTMLParser):
    def __init__(self):
        super().__init__()
        self.url = None

    def handle_starttag(self, tag, attrs):
        fields = dict(attrs)
        if tag == 'button' and 'start-visionneuse' in fields.get('class', '').split():
            self.url = fields.get('data-visionneuse-url')


def sources(record, cache):
    page = fetch(BASE+'brevets?detail='+str(record), cache / f'{record}.html')
    button = ViewerButton()
    button.feed(page.decode())
    if not button.url:
        raise ValueError(f'No public viewer found for record {record}')
    info = json.loads(fetch(urljoin(BASE, button.url), cache / f'{record}.json'))
    return info['medias'][0]['sources']


def download(record, leaves, size, cache):
    items = sources(record, cache)
    print(f'INPI record {record}, {len(items)} leaves', flush=True)
    for leaf in leaves:
        if leaf < 1 or leaf > len(items):
            raise ValueError(f'Leaf {leaf} out of range')
        item = items[leaf-1]
        filename = cache / f'{record}-p{leaf}-{size}.jpg'
        url = item['src']+'?'+urlencode({'size': f'!{size},{size}'})
        data = fetch(url, filename)
        if not data.startswith(b'\xff\xd8'):
            filename.unlink()
            raise ValueError('Image response was not JPEG')
        print(leaf, filename, urljoin(BASE,item['ARKLink']), flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('record', type=int)
    ap.add_argument('leaves', nargs='*', type=int)
    ap.add_argument('--size', type=int, default=1600)
    ap.add_argument('--cache', type=Path, default=Path('.cache'))
    args = ap.parse_args()
    download(args.record, args.leaves, args.size, args.cache)
