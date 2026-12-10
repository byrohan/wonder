"""Frozen-rule test at Landaa Giraavaru on two non-overlapping published surveys."""
import argparse
import csv
import hashlib
import re
import subprocess
from collections import Counter, defaultdict
from dataclasses import replace
from datetime import date, datetime, time, timedelta
from functools import lru_cache
from pathlib import Path

import ephem
import openpyxl

from replay import make_cycles, replay, select_pairs
from scoring import compare_methods, summarize, write_csv, write_json
from source_data import ROOT, Observation, Site, get_workbook, table

SOURCES = {
    'monfared.csv': ('https://pmc-oa-opendata.s3.amazonaws.com/PMC10621594.1/peerj-11-16315-s001.csv',
                     '7146fc32036e2f2de1a76354d49bdb2f14819f360417550d399a0502428bbd20'),
    'errington.xlsx': ('https://ndownloader.figshare.com/files/58241500',
                       '895934b77fabf20bc08b7e27a5bfdbd42535868be496e5e4efd61c96ebe1b6d0'),
}
LANDAA = Site(1, 'Maldives', 'Landaa Giraavaru', 'house reef', 5.2862)
FREEZE = date(2023, 12, 17)


def download(name):
    url, expected = SOURCES[name]
    path = ROOT / '.cache' / name
    path.parent.mkdir(exist_ok=True)
    if not path.exists():
        tmp = path.with_suffix('.part')
        subprocess.run(['curl', '-fLsS', '--retry', '2', '--max-time', '120', url, '-o', str(tmp)], check=True)
        if hashlib.sha256(tmp.read_bytes()).hexdigest() != expected:
            raise ValueError('Unexpected download hash: ' + name)
        tmp.replace(path)
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError('Unexpected cached hash: ' + name)
    return path


@lru_cache(None)
def closest_moon(night, offset):
    # Search on both sides of the local civil date. Resolve an integer-day tie
    # toward the later moon, matching the CSD range of -15 through +14.
    utc = datetime.combine(night, time(12)) - timedelta(hours=offset)
    moons = [(func(utc).datetime() + timedelta(hours=offset)).date()
             for func in (ephem.previous_full_moon, ephem.next_full_moon)]
    return min(moons, key=lambda d: (abs((d - night).days), -d.toordinal()))


def load(workbook=None):
    book = openpyxl.load_workbook(get_workbook(workbook), read_only=True, data_only=True)
    try:
        known = {r['Current_Species'].strip() for r in table(book, 'tblCoralSpecies')
                 if r['Current_Genus'].strip() == 'Acropora' and not r['O_n'].strip()}
    finally:
        book.close()
    with download('monfared.csv').open(encoding='latin-1', newline='') as f:
        old = list(csv.DictReader(f))
    book = openpyxl.load_workbook(download('errington.xlsx'), read_only=True, data_only=True)
    try:
        new = [r for r in table(book, 'Sheet1') if r['Year']]
    finally:
        book.close()
    observations, provenance, audits = [], [], {}
    for study, records in [('Monfared 2023', old), ('Errington 2025', new)]:
        counts, differences, rejected_names = Counter(), Counter(), Counter()
        for rowno, r in enumerate(records, start=2):
            counts['data_rows'] += 1
            if r.get('Atoll', 'Baa').strip() != 'Baa' or r['Genus'].strip() != 'Acropora':
                continue
            counts['landaa_acropora_rows'] += 1
            species = r['Species'].strip()
            if not re.fullmatch('[a-z]+', species) or species not in known:
                rejected_names[species] += 1
                continue
            clock = str(r['Spawned_Male_Time']).strip()
            if not re.fullmatch(r'\d{1,2}:\d{2}(:\d{2})?', clock):
                counts['missing_release_clock'] += 1
                continue
            night = datetime.strptime(str(int(r['Spawn_Date'])), '%Y%m%d').date()
            assert night.year == int(r['Year'])
            assert (night.year <= 2023) == (study == 'Monfared 2023')
            moon = closest_moon(night, 5)
            phase = (night - moon).days
            assert -15 <= phase <= 14
            differences[phase - int(r['Proximity_to_FM'])] += 1
            full_name = 'Acropora ' + species
            obs = Observation(rowno, LANDAA, full_name, night, moon, phase, 1 if study=='Monfared 2023' else 2,
                              True, True, clock, '')
            observations.append(obs)
            provenance.append(dict(study=study, source_row=rowno, zone=str(r.get('Zone', '')).strip(),
                                   site=LANDAA.site, species=full_name, night=night, moon=moon,
                                   phase=phase, reported_phase=int(r['Proximity_to_FM'])))
            counts['retained'] += 1
        audits[study] = dict(counts=dict(counts), rejected_names=dict(rejected_names),
                             astronomy_minus_reported_phase=dict(differences))
    return observations, provenance, audits


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--source', type=Path, help='Local version-1 CSD workbook for nomenclature check')
    cli.add_argument('--out', type=Path, default=ROOT / 'results' / 'maldives')
    args = cli.parse_args()
    obs, prov, audit = load(args.source)
    cycles = make_cycles(obs)
    p, rows = replay(cycles, first_test_season=2024, freeze_by=FREEZE)
    test = [c for c in cycles if c.season >= 2024]
    out = summarize(test, p, rows, args.out)
    groups = defaultdict(list)
    for r in prov:
        groups[r['moon'], r['species'], r['night']].append(r)
    write_csv(args.out / 'recorded_nights.csv', [
        dict(site_id=1, country='Maldives', site=LANDAA.site, subsite=LANDAA.subsite, hemisphere='N',
             season=moon.year, moon=moon, species=s, night=night, phase=(night-moon).days,
             study=v[0]['study'], source_rows='|'.join(str(r['source_row']) for r in v))
        for (moon, s, night), v in sorted(groups.items())])

    # Quantify dependence of training eligibility on the earlier study's spatial
    # resolution. The later worksheet does not supply those zone names.
    local = []
    for r, source in zip(obs, prov, strict=True):
        if r.night.year <= 2023:
            zone = ' '.join(source['zone'].casefold().split())
            local.append(replace(r, site=Site(1, 'Maldives', LANDAA.site, zone, LANDAA.latitude)))
    old_cycles = [c for c in cycles if c.season <= 2023]
    old_pairs = select_pairs(old_cycles)
    train_zone = make_cycles(local)
    zone_support = []
    for zone in sorted({c.site for c in train_zone}):
        pairs = select_pairs([c for c in train_zone if c.site == zone])
        zone_support.extend(dict(zone=zone.subsite, target=t, cue=h.cue) for t,h in pairs.items())
    write_csv(args.out / 'training_zone_policies.csv', zone_support, ['zone','target','cue'])
    audit['training_geography'] = dict(island_target_policies=len(old_pairs), zones=len({r.site for r in local}),
                                       total_within_zone_policies=len(zone_support))
    write_json(args.out / 'source_audit.json', audit)
    print(f"Frozen Maldives test: {out['advance']}/{out['targets']} eligible target firsts, {out['issues']} issues.")
    print(compare_methods(rows))

if __name__ == '__main__':
    main()
