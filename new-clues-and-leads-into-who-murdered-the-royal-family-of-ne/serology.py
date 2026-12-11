"""Summarize the report's serology appendix without disclosing individual profiles."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re

from audit import ROOT, fetch, pdf


def roster(text):
    # The first field uses a legacy Nepali font. Read the printed serial
    # numbers and the final Latin ABO/Rh values only.
    number_map = str.maketrans("!@#$%^&*()", "1234567890")
    rows = re.findall(r'^([!@#$%^&*()]+)=.*?\s(AB|A|B|O)[+-]\s*$', text, re.M)
    serials = [int(n.translate(number_map)) for n, group in rows]
    if serials != list(range(1, len(rows) + 1)) or len(rows) != 14:
        raise ValueError("the roster does not contain the expected fourteen numbered entries")
    return Counter(group for number, group in rows)


def examination(text):
    rows = {}
    for line in text.splitlines():
        match = re.match(r'^\s*(\d+\.?[a-f]?)\.?\s+(Positive|Negative|…)\s', line)
        if not match:
            continue
        number, response = match.groups()
        ident = number.replace(".", "")
        if ident in rows:
            raise ValueError(f"duplicate exhibit {ident}")
        typed = re.search(r'"(AB|A|B|O)"', line)
        if response == "Positive" and "Human" in line:
            if typed:
                category = typed[1]
            elif "Inconclusive" in line:
                category = "inconclusive"
            elif "Insufficient" in line:
                category = "insufficient"
            else:
                raise ValueError(f"unreadable grouping for {ident}")
        elif response == "Negative":
            category = "negative"
        elif "Saliva Present" in line:
            category = "saliva"
        else:
            raise ValueError(f"unreadable test entry for {ident}")
        rows[ident] = category
    if len(rows) != 28:
        raise ValueError(f"expected 28 exhibit rows, found {len(rows)}")
    return rows


def opinion(text):
    # Isolate the eight numbered English conclusions. Later sections repeat
    # parts of the report in another language and carry independent numbering.
    items = re.split(r'(?:^|\n)\s*[1-8]\.\s+', text.strip())[1:9]
    if len(items) != 8:
        raise ValueError("expected eight numbered conclusions")
    sets = []
    for sentence in items:
        match = re.search(r'exhibit nos?\.\s*(.*?)\s+(?:were|could|having|\.)',
                          sentence + ' .', re.I | re.S)
        if not match:
            raise ValueError("unreadable exhibit list in the opinion")
        # The PDF extracts the printed ID 18a once as '1 8a'.
        series = re.sub(r'\b1\s+8a\b', '18a', match[1])
        sets.append(set(re.findall(r'\b\d+[a-f]?\b', series)))
    return sets


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=ROOT / ".sources")
    args = parser.parse_args()
    sources = json.loads((ROOT / "sources.json").read_text())
    doc = pdf(fetch(args.cache, "durbar", sources["durbar"]))
    first, second = (doc.pages[i].extract_text() for i in (122, 123))
    people, tests = first.split("Details of examination:", 1)
    groups = roster(people)
    table_end, conclusions = second.split("Opinion:", 1)
    exhibits = examination(tests + "\n" + table_end)
    statements = opinion(conclusions)
    by = {label: {n for n, value in exhibits.items() if value == label}
          for label in set(exhibits.values())}
    unresolved = by['inconclusive'] | by['insufficient']
    human = by['A'] | by['AB'] | by['B'] | unresolved
    comparisons = [
        (human, statements[0]), (by['A'], statements[1]),
        (by['AB'], statements[2]), (by['B'], statements[3]),
        (by['inconclusive'], statements[4]), (by['insufficient'], statements[5]),
        (by['negative'], statements[6]), (by['saliva'], statements[7]),
    ]
    if any(table != finding for table, finding in comparisons):
        raise ValueError("the table and numbered opinion disagree on exhibit IDs")
    print("Roster ABO groups (14 entries, Rh omitted):", dict(sorted(groups.items())))
    print(f"Exhibit rows: {len(exhibits)}; human blood: {len(human)}; "
          f"negative for blood: {len(by['negative'])}; separate saliva rows: {len(by['saliva'])}")
    print("Human blood rows:", {k: len(by[k]) for k in ["A", "AB", "B", "inconclusive", "insufficient"]})
    print("All eight numbered opinions agree with the exhibit table on the checked sets.")


if __name__ == "__main__":
    main()
