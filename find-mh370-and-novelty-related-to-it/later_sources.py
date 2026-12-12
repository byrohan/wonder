"""Public 2018 government diagrams, and 2025-26 AIS sources at a fixed revision."""
from sources import REV,retrieve,digest




PAGES={
    10:('https://web.archive.org/web/20210411182714id_/http://www.mh370.gov.my/en/mh370-underwater-search-2018?download=132:3-april-2018-english-version',
        'c5ec6e4c39215db3b9041095f0cab686806ab5a1787ee9a5c80b58cde7e7d7c8'),
    18:('https://web.archive.org/web/20190920215828id_/http://mh370.gov.my/en/mh370-underwater-search-2018?download=150:29-may-2018-english-version',
        '48421a60fad43a7bb5d5bc7cc3d3d03c454af9d151de7fcb69f013011b5f99ac'),
}
def document(n):
    url,sha=PAGES[n]
    return retrieve(url,f'update{n}.pdf',sha)
def source(name):
    return retrieve(f'https://raw.githubusercontent.com/lilani-dk/mh370-open-search-map/{REV}/sources/'+name,name)

if __name__=='__main__':
    for file in ['oi-2018-traced.md','caption-phases.json','caption-positions.json']:
        path=source(file)
        print(path,digest(path))
    for n in PAGES:
        try:
            print(document(n))
        except Exception as exc:
            print(exc)
