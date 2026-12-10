"""Measure how much of the reach gap is already present in the recorded observations."""
from collections import defaultdict
from statistics import mean

from scoring import write_csv


def decompose(cycles, single, multi, dest):
    def key(r):
        return (r['site_id'], r['moon'], r['target'])
    indexed = {name:{key(r):r for r in rows} for name,rows in [('one',single),('many',multi)]}
    events = []
    for c in cycles:
        for target, observed in sorted(c.dates.items()):
            others = [d[0] for s,d in c.dates.items() if s != target]
            earlier = min(others) if others and min(others)<observed[0] else None
            r = dict(site_id=c.site.id, country=c.site.country, site=c.site.site,
                     subsite=c.site.subsite, season=c.season, moon=c.moon, target=target,
                     first=observed[0], recorded_nights=len(observed),
                     earliest_other=earlier, max_possible_lead=(observed[0]-earlier).days if earlier else 0)
            for m in indexed:
                match = indexed[m].get((c.site.id,c.moon,target))
                r[m+'_eligible'] = int(match is not None)
                r[m+'_lead'] = (observed[0]-match['issue']).days if match and match['issue'] else 0
                assert r[m+'_lead'] <= r['max_possible_lead']
            events.append(r)
    write_csv(dest/'target_opportunities.csv',events)
    summary = []
    for cohort, group in [('all_recorded', events),('one_eligible',[r for r in events if r['one_eligible']]),
                          ('many_eligible',[r for r in events if r['many_eligible']])]:
        for min_lead in (1,2,3):
            summary.append(dict(cohort=cohort,minimum_lead=min_lead,recorded_firsts=len(group),
                                any_earlier_record=sum(r['max_possible_lead']>=min_lead for r in group),
                                one_cue_notices=sum(r['one_lead']>=min_lead for r in group),
                                many_cue_notices=sum(r['many_lead']>=min_lead for r in group)))
    write_csv(dest/'reach.csv',summary)

    # Secondary endpoint: reuse the first-event forecast without reissuing it.
    # Account for each distinct recorded target night once, including later nights.
    seen_nights = {(c.site.id,c.moon,t): dates for c in cycles for t,dates in c.dates.items()}
    all_night_rows = []
    for m, l in [('one',single),('many',multi)]:
        n = sum(len(seen_nights.get(key(r),())) for r in l)
        scores = [(r,d) for r in l if r['status']=='advance' for d in seen_nights[key(r)]]
        out = dict(roster=m, all_eligible_recorded_nights=n, nights_with_prior_issue=len(scores))
        for method in ('calendar','cue'):
            errors = [abs((d-r[method+'_night']).days) for r,d in scores]
            out[method+'_mae'] = mean(errors) if errors else None
            out[method+'_coverage'] = mean(r[method+'_lo']<=d<=r[method+'_hi'] for r,d in scores) if scores else None
        all_night_rows.append(out)
    write_csv(dest/'all_nights.csv',all_night_rows)

    # Equivalent to selecting a uniformly random issue night and then a uniformly
    # random scored target that night. Each shared field visit receives one vote.
    effects=[]
    for name,rows in [('one',single),('many',multi)]:
        visits=defaultdict(list)
        for r in rows:
            if r['status']=='advance':
                visits[r['site_id'],r['issue']].append(r)
        stats=dict(roster=name,issue_visits=len(visits),scored_targets=sum(map(len,visits.values())))
        for m in ('calendar','cue'):
            v=[mean(abs((r['target_first']-r[m+'_night']).days) for r in rs) for rs in visits.values()]
            stats[m+'_equal_visit_mae']=mean(v) if v else None
        effects.append(stats)
    write_csv(dest/'equal_visit.csv',effects)
    return summary
