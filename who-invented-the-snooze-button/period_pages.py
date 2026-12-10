"""Print selected pages or search the embedded text of historical periodicals.

The three Keystone volumes total about 2 GB. Specify only the volumes needed.
Requires Python 3, curl and pypdf.
"""
import argparse
from pathlib import Path
import re
import subprocess
import tempfile
from pypdf import PdfReader

KEYSTONE = 'https://pubs.nawcc.org/images/stories/Keystone/Full_PDFs/'
SOURCES = {
    'jan': KEYSTONE + 'Vol28_Jan-Mar1907.pdf',
    'apr': KEYSTONE + 'Vol28_Apr-Oct1907.pdf',
    'nov': KEYSTONE + 'Vol28_Nov-Dec1907.pdf',
    'ingham': 'https://www.cadl.org/lhonline/ICN1950-07-27.pdf',
    'trautman': 'https://patentimages.storage.googleapis.com/b3/63/83/420ca66ebf700f/US871900.pdf',
}


def local_copy(url, cache):
    path = cache / url.rsplit('/', 1)[1]
    if path.is_file():
        return path
    cache.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=cache, delete=False) as stream:
        temp = Path(stream.name)
    try:
        subprocess.run(['curl', '-fsSL', '--max-time', '900', '--retry', '1',
                        '-o', str(temp), url], check=True)
        with temp.open('rb') as stream:
            if stream.read(5) != b'%PDF-':
                raise ValueError('Expected PDF')
        temp.replace(path)
    finally:
        if temp.exists():
            temp.unlink()
    return path


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('sources', choices=SOURCES, nargs='+')
    parser.add_argument('--page', type=int, help='One-based PDF page')
    parser.add_argument('--pattern', help='Search page text, ignoring line breaks and case')
    parser.add_argument('--cache', type=Path, default=Path('.cache'))
    args = parser.parse_args()
    if not args.page and not args.pattern:
        parser.error('Specify a page or search pattern.')
    regex = re.compile(args.pattern, re.I) if args.pattern else None
    for key in args.sources:
        url = SOURCES[key]
        doc = PdfReader(str(local_copy(url, args.cache)))
        pages = [args.page] if args.page else range(1, len(doc.pages)+1)
        hits = 0
        for number in pages:
            if number < 1 or number > len(doc.pages):
                parser.error(f'Page out of range in {key}')
            value = ' '.join((doc.pages[number-1].extract_text() or '').split())
            if regex:
                for match in regex.finditer(value):
                    hits += 1
                    print(url+f'#page={number}', value[max(0,match.start()-90):match.end()+160])
            else:
                print(url+f'#page={number}', value or '[Image-only page. Open the link to inspect the scan.]')
        if regex:
            print(f'{key}: {len(pages)} PDF pages, {hits} matches')
