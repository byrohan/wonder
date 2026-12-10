"""Rolling-origin replay with one preselected, recurring cue per target and season."""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from datetime import date, timedelta
from fractions import Fraction
from itertools import groupby
from math import ceil

from source_data import Site

DAY = timedelta(days=1)
LAST_PHASE = 14  # Full-moon-centred cycle, in the CSD's integer convention.


@dataclass(frozen=True)
class Cycle:
    site: Site
    moon: date
    dates: dict  # species -> sorted tuple of distinct recorded dates

    @property
    def season(self):
        return self.site.season(self.moon)


def make_cycles(observations):
    groups = defaultdict(lambda: defaultdict(set))
    for r in observations:
        groups[r.site, r.moon][r.species].add(r.night)
    return [Cycle(site, moon, {s: tuple(sorted(nights)) for s, nights in species.items()})
            for (site, moon), species in sorted(groups.items())]


@dataclass(frozen=True)
class History:
    cue: str
    target: str
    positive_seasons: int
    joint_seasons: int
    joint_cycles: int
    lags: tuple
    target_phases: tuple
    target_moons: tuple
    joint_moons: tuple
    all_lags: tuple

    def ranking(self):
        return (-self.positive_seasons, -self.joint_seasons,
                -Fraction(len(self.lags), self.joint_cycles), self.cue)


def select_pairs(cycles, min_seasons=2):
    """Pure historical selection. The evaluation roster never enters this function."""
    phase = defaultdict(list)
    joint = defaultdict(list)
    for cycle in cycles:
        first = {s: (days[0] - cycle.moon).days for s, days in cycle.dates.items()}
        for target, target_phase in first.items():
            phase[target].append((cycle.moon, target_phase))
            for cue, cue_phase in first.items():
                if cue != target:
                    joint[target, cue].append((cycle.season, cycle.moon, target_phase - cue_phase))

    chosen = {}
    for (target, cue), past in joint.items():
        earlier = [(s, lag) for s, _, lag in past if lag > 0]
        positive_years = len({s for s, _ in earlier})
        if positive_years < min_seasons or 2 * len(earlier) <= len(past):
            continue
        history = History(cue, target, positive_years, len({s for s, _, _ in past}), len(past),
                          tuple(lag for _, lag in earlier),
                          tuple(p for _, p in phase[target]), tuple(m for m, _ in phase[target]),
                          tuple(m for _, m, _ in past), tuple(lag for _, _, lag in past))
        if target not in chosen or history.ranking() < chosen[target].ranking():
            chosen[target] = history
    return dict(sorted(chosen.items()))


def quantile(sample, p):
    # Left empirical quantile, including the lower of the two central integer dates.
    return sorted(sample)[max(0, ceil(p * len(sample)) - 1)]


def predict(history, moon, issue):
    """All dates here are known on the issue night. Both methods target the same future."""
    issue_phase = (issue - moon).days
    assert issue_phase < LAST_PHASE
    earliest = issue_phase + 1
    baseline_sample = [p for p in history.target_phases if p >= earliest]
    lag_sample = [min(LAST_PHASE, issue_phase + lag) for lag in history.lags]
    out = {'calendar_future_history_n': len(baseline_sample)}
    for name, sample in [('calendar', baseline_sample or [earliest]), ('cue', lag_sample)]:
        for label, p in [('night', 0.5), ('lo', 0.1), ('hi', 0.9)]:
            out[name + '_' + label] = moon + DAY * quantile(sample, p)
    return out


def replay(cycles, min_seasons=2, first_test_season=None, freeze_by=None):
    ledgers, policies = [], []
    for site, local_cycles in groupby(sorted(cycles, key=lambda c: (c.site, c.moon)), key=lambda c: c.site):
        local_cycles = list(local_cycles)
        for season, test in groupby(local_cycles, key=lambda c: c.season):
            if first_test_season is not None and season < first_test_season:
                continue
            freeze = site.season_start(season) - 15 * DAY
            if freeze_by is not None:
                freeze = min(freeze, freeze_by)
            # Discard a whole cycle if its latest possible date crosses the freeze.
            train = [c for c in local_cycles if c.moon + LAST_PHASE * DAY < freeze]
            chosen = select_pairs(train, min_seasons)
            common = dict(site_id=site.id, country=site.country, site=site.site, subsite=site.subsite,
                          season=season, freeze_date=freeze)
            for target, h in chosen.items():
                policies.append(dict(**common, target=target, cue=h.cue,
                                     train_moon_max=max(c.moon for c in train),
                                     target_cycles=len(h.target_phases), joint_cycles=h.joint_cycles,
                                     positive_cycles=len(h.lags), joint_seasons=h.joint_seasons,
                                     positive_seasons=h.positive_seasons,
                                     target_moons='|'.join(map(str, h.target_moons)),
                                     target_phases='|'.join(map(str, h.target_phases)),
                                     joint_moons='|'.join(map(str, h.joint_moons)),
                                     joint_lags='|'.join(map(str, h.all_lags))))
            for cycle in test:
                # Real-time state machine: dates arrive in order. Each night's
                # observations are available together only at the end of that date.
                by_night = defaultdict(set)
                for species, dates in cycle.dates.items():
                    for d in dates:
                        by_night[d].add(species)
                issued = {}
                seen = set()
                for night, observed in sorted(by_night.items()):
                    seen.update(observed)
                    for target, h in chosen.items():
                        if target not in seen and target not in issued and h.cue in observed:
                            if (night - cycle.moon).days < LAST_PHASE:
                                issued[target] = (night, predict(h, cycle.moon, night))

                # Attach retrospective outcomes after the issue loop.
                for target, h in chosen.items():
                    target_dates = cycle.dates.get(target, ())
                    cue_dates = cycle.dates.get(h.cue, ())
                    row = dict(**common, moon=cycle.moon, target=target, cue=h.cue,
                               cue_first=cue_dates[0] if cue_dates else None,
                               target_first=target_dates[0] if target_dates else None,
                               target_nights='|'.join(map(str, target_dates)),
                               target_n=len(target_dates), issue=None,
                               calendar_future_history_n=None,
                               calendar_night=None, calendar_lo=None, calendar_hi=None,
                               cue_night=None, cue_lo=None, cue_hi=None)
                    if target in issued:
                        row['issue'], forecast = issued[target]
                        row.update(forecast)
                        status = 'advance' if target_dates else 'issued_target_unrecorded'
                    elif not target_dates:
                        status = 'horizon_closed' if cue_dates else 'neither_recorded'
                    elif not cue_dates:
                        status = 'cue_unrecorded'
                    elif cue_dates[0] == target_dates[0]:
                        status = 'same_night'
                    else:
                        status = 'target_before_cue'
                    row['status'] = status
                    if target_dates and row['issue']:
                        assert row['issue'] < target_dates[0]
                    ledgers.append(row)
    return policies, ledgers
