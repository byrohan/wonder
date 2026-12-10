"""Search the French patent office's public 1791–1901 historical catalogue."""
import argparse
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
from urllib.parse import urlencode
from patents import fetch

BASE = 'https://archives.inpi.fr/'
ENGINE = 'arko_default_63f395e1547dd--'
FIELD = 'filtreGroupes[groupes][0][arko_default_6409ada8d6374]'


class TableRows(HTMLParser):
    def __init__(self):
        super().__init__()
        self.rows = []
        self.row = []
        self.cell = None

    def handle_starttag(self, tag, attrs):
        if tag == 'tr':
            self.row = []
        if tag == 'td':
            self.cell = []

    def handle_endtag(self, tag):
        if tag == 'td' and self.cell is not None:
            self.row.append(' '.join(''.join(self.cell).split()))
            self.cell = None
        if tag == 'tr' and self.row:
            self.rows.append(self.row)

    def handle_data(self, data):
        if self.cell is not None:
            self.cell.append(data)


def catalogue(term, cache):
    offset = 0
    while True:
        options = {
            'filtreGroupes[mode]':'simple', 'filtreGroupes[op]':'AND',
            FIELD+'[op]':'AND', FIELD+'[q][]':term, FIELD+'[extras][mode]':'input',
            'from':offset, 'resultSize':50, 'contenuIds[]':838591,
            'modeRestit':'arko_default_63f397c19a653',
        }
        url = BASE + '_recherche-api/search/1?' + urlencode({ENGINE+k:v for k,v in options.items()})
        key = hashlib.sha256(url.encode()).hexdigest()[:16]
        result = json.loads(fetch(url, cache / f'inpi-{key}.json'))
        rows = TableRows()
        rows.feed(result['html'])
        if not rows.rows and offset < result['total']:
            raise ValueError('Missing result table')
        if len(rows.rows) != len(result['results']):
            raise ValueError('Record and title counts differ')
        for record, cells in zip(result['results'], rows.rows):
            yield (record['intitule'], *cells[:4], BASE+'brevets?detail='+str(record['id']))
        offset += len(rows.rows)
        if offset >= result['total']:
            return


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('terms', nargs='+')
    ap.add_argument('--cache', type=Path, default=Path('.cache'))
    args = ap.parse_args()
    records = {}
    for term in args.terms:
        for record in catalogue(term, args.cache):
            records[record[0]] = record
    print('shelfmark\ttitle\tpatent_number\tfiling_date\tapplicants\trecord')
    for record in records.values():
        print('\t'.join(record))
