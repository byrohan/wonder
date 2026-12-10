"""Search public OCR of digitized trade-journal volumes for a person or patent."""
import argparse
import json
from pathlib import Path
import re
from urllib.parse import quote
from xml.etree import ElementTree
from patents import fetch

VOLUMES = [
    'jewelerscircular00unse_62', 'jewelerscircular00unse_53',
    'jewelerscircular00unse_54', 'jewelerscircular00unse_55',
    'jewelerscircular00unse_56',
]
PATTERN = r'tra[uon]t[t]?ma[nm]|871[,.\s]*900|87[ilI][,.\s]*9[0o][0o]'


def source_file(item, suffix, cache):
    metadata = json.loads(fetch('https://archive.org/metadata/' + item, cache / (item + '.json')))
    name = next(f['name'] for f in metadata['files'] if f['name'].endswith(suffix))
    url = 'https://archive.org/download/' + item + '/' + quote(name)
    return fetch(url, cache / name)


def volume_text(item, cache):
    return source_file(item, '_djvu.txt', cache).decode('utf-8', 'replace')


def scan_pages(item, pattern, cache):
    pages = ElementTree.fromstring(source_file(item, '_djvu.xml', cache))
    for index, page in enumerate(pages.iter('OBJECT')):
        text = ' '.join(word.text or '' for word in page.iter('WORD'))
        if pattern.search(text):
            url = f'https://archive.org/download/{item}/page/n{index}.jpg'
            file = cache / f'{item}-n{index}.jpg'
            image = fetch(url, file)
            if not image.startswith(b'\xff\xd8'):
                file.unlink()
                raise ValueError('Expected a JPEG page scan')
            print(f'{item}, scan leaf {index}: {url} ({file})')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache', type=Path, default=Path('.cache'))
    parser.add_argument('--pages', action='store_true', help='Locate matching OCR pages and fetch their original images')
    parser.add_argument('--pattern', default=PATTERN)
    parser.add_argument('items', nargs='*')
    args = parser.parse_args()
    regex = re.compile(args.pattern, re.I)
    for item in args.items or VOLUMES:
        if args.pages:
            scan_pages(item, regex, args.cache)
            continue
        text = volume_text(item, args.cache)
        hits = list(regex.finditer(text))
        print(f'{item}: {len(text):,} characters, {len(hits)} hits')
        for m in hits:
            excerpt = text[max(m.start()-125, 0):m.end()+125]
            print('   ', ' '.join(excerpt.split()))
