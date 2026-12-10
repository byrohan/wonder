"""Reproduce the primary CSD replay and compact, prespecified record-definition checks."""
import argparse
from collections import defaultdict
from pathlib import Path

from replay import make_cycles, replay
from scoring import compare_methods, summarize, write_csv, write_json
from source_data import ROOT, load_observations


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--source', type=Path, help='Existing v1 workbook; default is a verified public download')
    cli.add_argument('--out', type=Path, default=ROOT / 'results' / 'csd')
    args = cli.parse_args()
    observations, audit, moon_differences = load_observations(args.source)
    primary = [r for r in observations if r.confirmed_release]
    cycles = make_cycles(primary)
    policies, ledger = replay(cycles)
    out = summarize(cycles, policies, ledger, args.out)
    ids = defaultdict(list)
    for r in primary:
        ids[(r.site, r.moon, r.species, r.night)].append((r.obs_id, r.reference_id))
    nights = [dict(site_id=site.id, country=site.country, site=site.site, subsite=site.subsite,
                   hemisphere="S" if site.latitude < 0 else "N",
                   season=site.season(moon), moon=moon, species=s, night=d, phase=(d - moon).days,
                   obs_ids='|'.join(str(i) for i, _ in v),
                   reference_ids='|'.join(map(str, sorted({ref for _, ref in v}))))
              for (site, moon, s, d), v in sorted(ids.items())]
    write_csv(args.out / 'recorded_nights.csv', nights)
    write_json(args.out / 'source_audit.json', dict(counts=audit, astronomical_minus_catalog_days=moon_differences))

    variants = []
    for name, sample, support in [
        ('primary', primary, 2),
        ('known_release_and_clock_time', [r for r in primary if r.timed], 2),
        ('include_unspecified_release_if_timed', [r for r in observations if r.confirmed_release or r.timed], 2),
        ('three_earlier_seasons', primary, 3),
    ]:
        _, rows = (policies, ledger) if name == 'primary' else replay(make_cycles(sample), support)
        variants.append(dict(record_definition=name, observations=len(sample), **compare_methods(rows)))
    keys = list(dict.fromkeys(k for r in variants for k in r))
    write_csv(args.out / 'sensitivity.csv', variants, keys)
    print(f"{out['advance']}/{out['targets']} eligible first recorded nights received notice.")
    print(f"MAE in nights: calendar {out.get('calendar_mae')}, cue {out.get('cue_mae')}.")

if __name__ == '__main__':
    main()
