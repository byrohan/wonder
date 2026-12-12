"""Check the printed date of GP-031 against contemporary JACC updates."""
from html.parser import HTMLParser
from sources import retrieve
from datetime import date
from geo import write_csv

SOURCES=[
 ('20150130023357','20150128','6cc88d37a5edabf52836ad463951ab83a0ebdec88809fb36850f52e3f3db5ddb',
  'suspended underwater search operations on 28 January','suspended',date(2015,1,28)),
 ('20150211232337','20150211','d2cca6e7612785e671cc97b20a899cfaec27e7eb4d4fafcbb1dabe27983cf61a',
  'recommenced search operations on 10 February','resumed',date(2015,2,10))]

class Text(HTMLParser):
    def __init__(self):
        super().__init__()
        self.values=[]
    def handle_data(self,value):
        self.values.append(value)

def run():
    entries=[]
    for stamp,key,sha,phrase,kind,day in SOURCES:
        url=f'https://web.archive.org/web/{stamp}id_/http://www.jacc.gov.au/families/operational_reports/opsearch-update-{key}.aspx'
        path=retrieve(url,f'op{key}.html',sha)
        parser=Text()
        parser.feed(path.read_bytes().decode('utf-8',errors='replace'))
        txt=' '.join(' '.join(parser.values).split())
        i=txt.index(phrase)
        assert 'Phoenix' in txt[i-70:i]
        entries.append(dict(date=day.isoformat(),event=kind,source=url))
    printed=date(2015,2,1)
    assert SOURCES[0][-1]<printed<SOURCES[1][-1]
    entries.insert(1,dict(date=printed.isoformat(),event='GP-031 report date',source='Contact Investigation Report, PDF p.65'))
    write_csv('chronology.csv',entries)
    print('The printed GP-031 date falls in the reported suspension.')

if __name__=='__main__':
    run()
