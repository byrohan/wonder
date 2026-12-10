"""Predict using historical reef cycles that share several observed early species."""
import argparse
from collections import Counter, defaultdict
from datetime import date
from math import log2
from pathlib import Path
from statistics import mean, median

from conditional_shift import PHASES, Past, run, smooth, weights
from maldives import FREEZE as LANDAA_FREEZE, load as maldives_data
from replay import DAY, LAST_PHASE, make_cycles
from scoring import bootstrap, compare_methods, width_curve, write_csv, write_json
from source_data import ROOT, load_observations
from taiwan import FOCAL, FREEZE as TAIWAN_FREEZE, REEFS, cycles_for, listed_visits, observed_dates

MODELS = ("target_only", "community_identity", "community_shift", "full_shift")


def forecast(past, target, seen, moon, issue):
    # Each prior target cycle contributes one donor. Repeated colonies and simultaneous
    # cue species never become additional independent target outcomes.
    donors = []
    joint_years = defaultdict(set)
    for cycle in past:
        if target not in cycle.dates:
            continue
        y = (cycle.dates[target][0]-cycle.moon).days
        phase = {s:(ds[0]-cycle.moon).days for s,ds in cycle.dates.items() if s != target}
        for s in phase:
            joint_years[s].add(cycle.season)
        donors.append((Past(cycle.season,cycle.moon.month,y), phase))
    current = {s:(d-moon).days for s,d in seen.items() if len(joint_years[s]) >= 2}
    assert all(d <= issue for d in seen.values()) and target not in seen
    baseline_w = weights([r[0] for r in donors],moon.month)
    conditional_w, phases, shifts, sizes = [], [], [], []
    used = set()
    for (record, observed), w in zip(donors,baseline_w,strict=True):
        old_cues = {s:observed[s] for s in current if s in observed and observed[s] < record.target}
        used.update(old_cues)
        deltas = [current[s]-value for s,value in old_cues.items()]
        n = len(deltas)
        sizes.append(n)
        shifts.append(median(deltas) if n else 0.)
        # At most a factor of two between a donor with no shared early species and
        # one with all supported species in today's observed set.
        conditional_w.append(w*(1 + n/max(1,len(current))))
        phases.append(record.target)
    stats = dict(seen_species=len(seen), supported_seen=len(current), used_species=len(used),
                 weighted_cue_names="|".join(sorted(used)), target_donors=len(donors),
                 donors_with_shared_cue=sum(n>0 for n in sizes), max_shared=max(sizes))
    methods = {
        "target_only": (phases, baseline_w),
        "community_identity": (phases, conditional_w),
        "community_shift": ([p+s*n/(n+2) for p,s,n in zip(phases,shifts,sizes,strict=True)],conditional_w),
        "full_shift": ([p+s for p,s in zip(phases,shifts,strict=True)],conditional_w),
    }
    q = (issue-moon).days
    pdfs = {}
    for m,(centers,w) in methods.items():
        unconditioned = smooth(centers,w)
        z = sum(p for phase,p in zip(PHASES,unconditioned) if phase > q)
        pdf = [p/z if phase > q else 0. for phase,p in zip(PHASES,unconditioned)]
        pdfs[m] = pdf
        cumulative = 0.
        for phase,p in zip(PHASES,pdf,strict=True):
            cumulative += p
            for name, pct in (("lo",.1),("night",.5),("hi",.9)):
                if cumulative >= pct:
                    stats.setdefault(m+"_"+name,moon+phase*DAY)
    return stats, pdfs


def evaluate(cycles, *, first_test=None, freeze_by=None, targets=None):
    _, rows = run(cycles,"many",first_test=first_test,freeze_by=freeze_by)
    if targets:
        rows = [r for r in rows if r["target"] in targets]
    lookup = {(c.site.id,c.moon):c for c in cycles}
    prior = {}
    for r in rows:
        if not r["issue"]:
            continue
        site, freeze = r["site_id"], r["freeze_date"]
        if (site,freeze) not in prior:
            prior[site,freeze] = [c for c in cycles if c.site.id==site and c.moon + LAST_PHASE*DAY < freeze]
        c = lookup[site,r["moon"]]
        seen = {s:min(days) for s,days in c.dates.items() if min(days)<=r["issue"]}
        info, pdfs = forecast(prior[site,freeze],r["target"],seen,c.moon,r["issue"])
        r.update(info)
        if r["target_first"]:
            true_phase = (r["target_first"]-r["moon"]).days
            for m,pdf in pdfs.items():
                r[m+"_logloss_bits"] = -log2(pdf[PHASES.index(true_phase)])
    return rows


def compare(rows, reference, model):
    # Reuse the common paired-score and matched-width routines with named projections.
    projected = []
    for row in rows:
        r = dict(row)
        for side,m in (("calendar",reference),("cue",model)):
            for k in ("night","lo","hi"):
                r[side+"_"+k] = row.get(m+"_"+k)
        projected.append(r)
    result = dict(reference=reference,model=model,**compare_methods(projected))
    paired = [r for r in rows if r["status"]=="advance"]
    if paired:
        _, widths = width_curve(projected)
        result.update({r["method"]+"_width_80":r["mean_nights"] for r in widths if r["coverage"]==.8})
        result["model_logloss_bits"] = mean(r[model+"_logloss_bits"] for r in paired)
        result["reference_logloss_bits"] = mean(r[reference+"_logloss_bits"] for r in paired)
        result["changed_dates"] = sum(r[model+"_night"] != r[reference+"_night"] for r in paired)
        result.update(bootstrap(projected,lambda r:(r["country"],r["site"])))
    return result


def export(cycles, dest, **kwargs):
    rows = evaluate(cycles,**kwargs)
    issues = [r for r in rows if r["issue"]]
    paired = [r for r in issues if r["status"]=="advance"]
    scores = []
    for ref, model in (("target_only","community_identity"),("community_identity","community_shift"),
                       ("target_only","community_shift"),("cue","community_shift"),("target_only","full_shift")):
        scores.append(compare(rows,ref,model))
    write_csv(dest/"scores.csv",scores,list(dict.fromkeys(k for r in scores for k in r)))
    write_csv(dest/"forecasts.csv",rows,list(dict.fromkeys(k for r in rows for k in r)))
    write_json(dest/"support.json",dict(issues=len(issues),paired=len(paired),
               shared_species_on_paired=dict(Counter(r["used_species"] for r in paired)),
               max_within_donor_species_on_paired=dict(Counter(r["max_shared"] for r in paired))))
    bysite = []
    for site in sorted({(r["site"],r["subsite"]) for r in paired}):
        local = [r for r in rows if (r["site"],r["subsite"]) == site]
        bysite.append(dict(site=site[0],subsite=site[1],**compare(local,"target_only","community_shift")))
    write_csv(dest/"by_subsite.csv",bysite)
    print(dest.name,[(r["model"],r.get("cue_mae"),r.get("delta_mae")) for r in scores])


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--source",type=Path)
    cli.add_argument("--dates",type=Path,default=ROOT/".cache/lin2023.xlsx")
    cli.add_argument("--visits",type=Path,default=ROOT/".cache/lin2023.docx")
    cli.add_argument("--out",type=Path,default=ROOT/"results/community")
    args = cli.parse_args()
    csd = [r for r in load_observations(args.source)[0] if r.confirmed_release]
    export(make_cycles(csd),args.out/"csd")
    taiwan = [r for r in csd if r.site.site=="Lyudao" and r.site.subsite in REEFS.values()]
    sites = {r.site.subsite:r.site for r in taiwan}
    new = [r for r in observed_dates(args.dates,sites) if r["night"].year>=2017]
    visits = {r for r in listed_visits(args.visits,sites) if r[1].year>=2017}
    export(make_cycles(taiwan)+cycles_for(new,visits),args.out/"taiwan",first_test=2017,freeze_by=TAIWAN_FREEZE,targets=FOCAL)
    landaa = make_cycles(maldives_data(args.source)[0])
    export(landaa,args.out/"landaa",first_test=2024,freeze_by=LANDAA_FREEZE)


if __name__ == "__main__":
    main()
