"""Verify byte-level provenance and context of hand-coded observations."""
import json
from pathlib import Path
from archive import fetch, lines, sha

def verify(table):
    """Check a small list of textual landmarks, not the truth of testimony."""
    digests = json.loads(Path('sources.json').read_text())
    by_doc = {}
    for doc, start, end, *anchors in table:
        if doc not in by_doc:
            if sha(fetch(doc)) != digests.get(doc):
                raise ValueError(f'{doc}: bytes have changed, review against citations before using')
            by_doc[doc] = lines(doc)
        passage = ' '.join(filter(None, by_doc[doc][start-1:end])).casefold()
        for marker in anchors:
            if marker.casefold() not in passage:
                raise ValueError(f'{doc} {start}-{end}: missing {marker!r}')
    return len(table)
