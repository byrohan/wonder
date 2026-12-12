"""Download MH370-CAPTION's source data as inert text. Compare the full time/position keys."""
from ship_tracks import trips,write_csv
from sources import retrieve,digest
import re
import json

def audit():
    rows=[]
    for season,phase,obs in trips():
        if season=='Dec2026':
            continue
        stem=('sc' if season=='2018' else 'phase')+phase[-1]
        path=retrieve('https://trise5631.github.io/'+stem+'.js','caption/'+stem+'.txt')
        raw=path.read_text().strip()
        assert raw.startswith('parse(')
        record,n=json.JSONDecoder().raw_decode(raw,6)
        assert re.fullmatch(r'(?:,\s*\d+)?\);?',raw[n:].strip())
        ship,=record['data']
        positions=record['data'][ship]
        original=[(v[0].removesuffix('Z'),float(v[1]),float(v[2])) for v in positions]
        saved=[(p['utc'],p['lat'],p['lon']) for p in obs]
        rows.append(dict(phase=phase,source=stem+'.js',sha256=digest(path),provided=len(original),
                         map_positions=len(saved),equal_sequence=saved==original,
                         unmatched=len(set(saved).symmetric_difference(original))))
        print(phase,len(original),len(saved),saved==original)
    write_csv('track_inputs.csv',rows)

if __name__=='__main__':
    audit()
