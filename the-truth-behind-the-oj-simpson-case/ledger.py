"""Check the manually selected index and its linked transcript landmarks."""
import importlib,json,re
from pathlib import Path
from evidence import verify

def read_index(doc):
    groups={}
    files=set()
    ids=set()
    for line in doc.splitlines():
        if line.startswith('## '):
            heading=line[3:]
        if not re.match(r'^\| [0-9]+ \|',line): continue
        number=int(line.split('|')[1])
        if number in ids:raise ValueError('duplicate ID')
        ids.add(number)
        groups.setdefault(heading,[]).append(number)
        name=re.search(r'\[([a-z_]+\.py)\]\(\1\) \|$',line)[1]
        if not Path(name).is_file():raise ValueError(name)
        files.add(name)
    if ids!=set(range(1,len(ids)+1)):raise ValueError('nonconsecutive IDs')
    return groups,files

def run():
    groups,files=read_index(Path('DISCREPANCIES.md').read_text())
    anchors=[]
    for name in sorted(files):
        module=importlib.import_module(name[:-3])
        anchors.extend(getattr(module,'CITES',[]))
    anchors=list(dict.fromkeys(tuple(x) for x in anchors))
    return dict(total=sum(map(len,groups.values())),counts={k:len(v) for k,v in groups.items()},
                ids=groups,linked_scripts=sorted(files),marker_sets_checked=verify(anchors),
                transcript_files=len({r[0] for r in anchors}))
if __name__=='__main__':print(json.dumps(run(),indent=2))
