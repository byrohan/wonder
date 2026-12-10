"""Independent ledger check from released species nights using SQL joins and ranks.

Needs only the Python standard library. No import of the forecast code.
"""
import argparse
import csv
import json
import sqlite3
from collections import Counter
from datetime import date, timedelta
from math import ceil, isclose
from pathlib import Path
from statistics import mean


def read_rows(path):
    with path.open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f))


def check(folder, first_season=None, freeze_by=None):
    db = sqlite3.connect(':memory:')
    db.executescript("""
        CREATE TABLE nights (sid INTEGER, yr INTEGER, moon TEXT, sp TEXT, night TEXT,
                             phase INTEGER, PRIMARY KEY(sid, moon, sp, night));
        CREATE TABLE cutoffs (sid INTEGER, yr INTEGER, freeze TEXT, PRIMARY KEY(sid, yr));
    """)
    nights = read_rows(folder / 'recorded_nights.csv')
    for r in nights:
        assert (date.fromisoformat(r['night']) - date.fromisoformat(r['moon'])).days == int(r['phase'])
    db.executemany('INSERT INTO nights VALUES (?,?,?,?,?,?)',
                   [(r['site_id'], r['season'], r['moon'], r['species'], r['night'], r['phase']) for r in nights])
    for sid, yr in db.execute('SELECT DISTINCT sid, yr FROM nights').fetchall():
        if first_season is not None and yr < first_season:
            continue
        # The paired season boundary is encoded by the source season convention.
        # Derive latitude independently from a released hemisphere field.
        sample = next(r for r in nights if int(r['site_id']) == sid)
        start_month = 7 if sample['hemisphere'] == 'S' else 1
        freeze = date(yr, start_month, 1) - timedelta(days=15)
        if freeze_by is not None:
            freeze = min(freeze, freeze_by)
        db.execute('INSERT INTO cutoffs VALUES (?,?,?)', (sid, yr, freeze.isoformat()))
    db.executescript("""
        CREATE TABLE firsts AS
        SELECT sid, yr, moon, sp, MIN(night) night, MIN(phase) phase FROM nights GROUP BY sid, yr, moon, sp;
        CREATE INDEX first_lookup ON firsts(sid, moon, sp);
        CREATE VIEW training AS
        SELECT c.sid, c.yr, f.yr past_season, f.moon, f.sp, f.phase
        FROM cutoffs c JOIN firsts f ON c.sid=f.sid AND date(f.moon,'+14 days')<c.freeze;
        CREATE TABLE joint AS
        SELECT a.sid, a.yr, a.past_season, a.moon, a.sp target, b.sp cue, a.phase-b.phase lag
        FROM training a JOIN training b ON a.sid=b.sid AND a.yr=b.yr AND a.moon=b.moon AND a.sp<>b.sp;
        CREATE TABLE chosen AS
        WITH tallies AS (
            SELECT sid, yr, target, cue, COUNT(*) joint_n, COUNT(DISTINCT past_season) joint_years,
                   SUM(lag>0) pos_n, COUNT(DISTINCT CASE WHEN lag>0 THEN past_season END) pos_years
            FROM joint GROUP BY sid, yr, target, cue
        ), ranked AS (
            SELECT *, ROW_NUMBER() OVER (PARTITION BY sid, yr, target
                ORDER BY pos_years DESC, joint_years DESC, 1.0*pos_n/joint_n DESC, cue) rk
            FROM tallies WHERE pos_years>=2 AND 2*pos_n>joint_n
        )
        SELECT * FROM ranked WHERE rk=1;
    """)
    policies = read_rows(folder / 'policies.csv')
    expected_policies = set(db.execute(
        'SELECT sid, yr, target, cue, joint_n, pos_n, joint_years, pos_years FROM chosen'))
    assert len(policies) == len(expected_policies)
    assert expected_policies == {
        (int(r['site_id']), int(r['season']), r['target'], r['cue'], int(r['joint_cycles']),
         int(r['positive_cycles']), int(r['joint_seasons']), int(r['positive_seasons'])) for r in policies}
    expected = db.execute("""
        SELECT c.sid,c.yr,moons.moon,c.target,c.cue,t.night,s.night
        FROM chosen c JOIN (SELECT DISTINCT sid,yr,moon FROM firsts) moons
        ON c.sid=moons.sid AND c.yr=moons.yr
        LEFT JOIN firsts t ON t.sid=c.sid AND t.moon=moons.moon AND t.sp=c.target
        LEFT JOIN firsts s ON s.sid=c.sid AND s.moon=moons.moon AND s.sp=c.cue
    """)
    ledger = read_rows(folder / 'forecasts.csv')
    actual = {(int(r['site_id']), int(r['season']), r['moon'], r['target']): r for r in ledger}
    assert len(actual) == len(ledger)
    n, paired_errors, statuses = 0, [], Counter()
    for sid, yr, moon, target, cue, t, s in expected:
        n += 1
        r = actual[sid, yr, moon, target]
        assert (r['cue'], r['target_first'], r['cue_first']) == (cue, t or '', s or '')
        dates = sorted(d for (d,) in db.execute('SELECT night FROM nights WHERE sid=? AND moon=? AND sp=?',
                                                (sid, moon, target)))
        assert '|'.join(dates) == r['target_nights'] and len(dates) == int(r['target_n'])
        anchor = date.fromisoformat(moon)
        last = anchor + timedelta(days=14)
        if s and (not t or s < t) and date.fromisoformat(s) < last:
            assert r['issue'] == s
            status = 'advance' if t else 'issued_target_unrecorded'
            start = (date.fromisoformat(s) - anchor).days
            phases = sorted(x for (x,) in db.execute(
                'SELECT phase FROM training WHERE sid=? AND yr=? AND sp=? AND phase>?',
                (sid, yr, target, start)))
            assert len(phases) == int(r['calendar_future_history_n'])
            delays = [x for (x,) in db.execute('SELECT lag FROM joint WHERE sid=? AND yr=? AND target=? AND cue=? AND lag>0',
                                               (sid, yr, target, cue))]
            for key, sample in [('calendar', phases or [start + 1]),
                                ('cue', sorted(min(14, start + x) for x in delays))]:
                for suffix, p in [('night', .5), ('lo', .1), ('hi', .9)]:
                    pred = anchor + timedelta(days=sample[ceil(len(sample)*p)-1])
                    assert pred.isoformat() == r[key + '_' + suffix] and date.fromisoformat(s) < pred <= last
            if t:
                paired_errors.append(tuple(abs((date.fromisoformat(t) - date.fromisoformat(r[k + '_night'])).days)
                                           for k in ('calendar', 'cue')))
        else:
            assert not r['issue'] and not r['cue_night'] and not r['calendar_night']
            if not t:
                status = 'horizon_closed' if s else 'neither_recorded'
            elif not s:
                status = 'cue_unrecorded'
            else:
                status = 'same_night' if t == s else 'target_before_cue'
        assert r['status'] == status
        statuses[status] += 1
    assert n == len(ledger)
    summary = json.loads((folder / 'summary.json').read_text())
    assert dict(statuses) == summary['statuses'] and len(paired_errors) == summary['advance']
    for i, k in enumerate(('calendar', 'cue')):
        if paired_errors:
            assert isclose(mean(p[i] for p in paired_errors), summary[k + '_mae'])
    print(f'Verified {len(expected_policies)} policies, {n} eligible target-cycles and {len(paired_errors)} paired forecasts.')

if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('folder', nargs='?', type=Path, default=Path(__file__).resolve().parent / 'results/csd')
    cli.add_argument('--first-season', type=int)
    cli.add_argument('--freeze-by', type=date.fromisoformat)
    args = cli.parse_args()
    check(args.folder, args.first_season, args.freeze_by)
