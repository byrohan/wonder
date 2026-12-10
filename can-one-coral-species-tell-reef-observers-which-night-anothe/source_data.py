"""Read and validate the v1 Coral Spawning Database. Never execute spreadsheet macros."""
from __future__ import annotations

import hashlib
import re
import subprocess
from collections import Counter
from dataclasses import dataclass
from datetime import date, datetime, timedelta
from functools import lru_cache
from pathlib import Path

import ephem
import openpyxl

URL = 'https://ndownloader.figshare.com/files/25048202'
SHA256 = 'a771879c77c7d360d891c77bb752b130165afac6c10cbba7d73c4d029147b5c0'
ROOT = Path(__file__).resolve().parent


def get_workbook(path=None):
    dest = Path(path) if path else ROOT / '.cache' / 'CSD_Tables.xlsx'
    if not dest.exists() and path is None:
        dest.parent.mkdir(exist_ok=True)
        tmp = dest.with_suffix('.tmp')
        subprocess.run(['curl', '--fail', '--location', '--silent', '--show-error',
                        '--retry', '2', '--max-time', '120', URL, '-o', str(tmp)], check=True)
        if hashlib.sha256(tmp.read_bytes()).hexdigest() != SHA256:
            raise ValueError('Unexpected downloaded workbook hash')
        tmp.replace(dest)
    if hashlib.sha256(dest.read_bytes()).hexdigest() != SHA256:
        raise ValueError(f'Unexpected source hash for {dest}')
    return dest


def table(workbook, name):
    values = iter(workbook[name].values)
    header = next(values)
    return [dict(zip(header, row, strict=True)) for row in values]


def index(rows, key):
    result = {r[key]: r for r in rows}
    assert len(result) == len(rows), f'Duplicate key: {key}'
    return result


@lru_cache(None)
def astronomical_moon(catalog_moon, utc_offset):
    # The date in the source provides a search interval. PyEphem computes the instant.
    start = ephem.Date(datetime.combine(catalog_moon - timedelta(days=3), datetime.min.time()))
    instant = ephem.next_full_moon(start).datetime()
    return (instant + timedelta(hours=utc_offset)).date()


@dataclass(frozen=True, order=True)
class Site:
    id: int
    country: str
    site: str
    subsite: str
    latitude: float

    def season(self, anchor):
        # Start year; July–June south of equator, January–December elsewhere.
        return anchor.year - int(self.latitude < 0 and anchor.month < 7)

    def season_start(self, year):
        return date(year, 7 if self.latitude < 0 else 1, 1)


@dataclass(frozen=True)
class Observation:
    obs_id: int
    site: Site
    species: str
    night: date
    moon: date
    phase: int
    reference_id: int
    confirmed_release: bool
    timed: bool
    start: str
    end: str


def load_observations(path=None):
    book = openpyxl.load_workbook(get_workbook(path), read_only=True, data_only=True)
    try:
        species = index(table(book, 'tblCoralSpecies'), 'Coral_ID')
        sites = index(table(book, 'tblSitesForSpawningObservations'), 'Subsite_ID')
        raw = index(table(book, 'tblSpawningObservations'), 'Obs_ID')
        by_site = index(table(book, 'SpawningObservationsBySite'), 'Obs_ID')
        assert raw.keys() == by_site.keys()
    finally:
        book.close()
    rows, totals, lunar_audit = [], Counter(), Counter()
    calendar_months = {}
    for obs_id, r in sorted(raw.items()):
        totals['source_records'] += 1
        taxon = species[r['Coral_ID']]
        location = sites[r['Subsite_ID']]
        joined = by_site[obs_id]
        for field in ['Country', 'Site', 'Subsite']:
            assert location[field].strip() == joined[field].strip()
        for field in ['Genus', 'O_n', 'Species', 'Date', 'DoNFM', 'DoSRtNFM', 'Situation']:
            assert r[field] == joined[field]
        genus, epithet = taxon['Current_Genus'].strip(), taxon['Current_Species'].strip()
        assert (genus, epithet) == (r['Genus'].strip(), r['Species'].strip())
        night = datetime.strptime(r['Date'], '%d/%m/%Y').date()
        moon = r['DoNFM'].date()
        phase = r['DoSRtNFM']
        assert (night - moon).days == phase and -15 <= phase <= 14
        moon_diff = (astronomical_moon(moon, r['Timezone']) - moon).days
        lunar_audit[moon_diff] += 1
        if r['Situation'].strip().lower() != 'in situ':
            continue
        totals['in_situ'] += 1
        month_key = (location['Country'], location['Site'], night.year, night.month)
        taxa, dates = calendar_months.setdefault(month_key, (set(), set()))
        taxa.add((genus, r['O_n'].strip(), epithet))
        dates.add(night)
        if r['O_n'].strip() or taxon['O_n'].strip() or not re.fullmatch(r'[A-Z][a-z]+', genus) or not re.fullmatch(r'[a-z]+', epithet):
            totals['uncertain_taxon_in_situ'] += 1
            continue
        totals['in_situ_verified_binomial'] += 1
        if moon_diff:
            totals['astronomy_disagrees_in_situ_verified'] += 1
            continue
        if re.search(r'\b(?:trap[s]?|inference|inferred)\b', r['Comments'], re.I):
            totals['explicitly_indirect'] += 1
            continue
        release = r['Gamete_release'].strip().lower()
        assert release in {'bundles', 'eggs', 'sperm', 'both separately', 'not recorded'}
        confirmed = release != 'not recorded'
        # Exact / approximate are both allowed. Unknown time is distinct from
        # an unspecified release type; date-only records are retained if release is recorded.
        timed = bool(r['Start_time'].strip() or r['End_time'].strip())
        site = Site(r['Subsite_ID'], location['Country'], location['Site'].strip(),
                    location['Subsite'].strip(), location['Latitude'])
        rows.append(Observation(obs_id, site, genus + ' ' + epithet, night, moon, phase,
                                r['Ref_ID'], confirmed, timed, r['Start_time'], r['End_time']))
        totals['known_release'] += int(confirmed)
        totals['known_release_and_time'] += int(confirmed and timed)
    totals['raw_multispecies_multinight_site_calendar_months'] = sum(
        len(taxa) >= 2 and len(dates) >= 2 for taxa, dates in calendar_months.values())
    return rows, dict(sorted(totals.items())), dict(sorted(lunar_audit.items()))
