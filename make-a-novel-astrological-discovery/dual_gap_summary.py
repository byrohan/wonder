"""Match integer-second detections to all continuous-time candidate enclosures."""

import argparse
from datetime import datetime, timedelta
import json
from pathlib import Path


def study(events_dir, bounds_dir, use_jpl, first=675, stop=2050):
    detections, clusters = [], []
    uncertain_only = 0
    evaluated = 0
    for y in range(first, stop):
        engine = ("de441" if y < 1900 else "de440s") if use_jpl else "moshier"
        hits = json.loads((events_dir / f"{engine}-dual-{y:04d}.json").read_text())
        bound = json.loads((bounds_dir / f"{engine}-bound0.02-{y:04d}.json").read_text())
        origin = datetime(y, 1, 1)

        def stamp(sec):
            return (origin + timedelta(seconds=sec)).isoformat(timespec="milliseconds")

        evaluated += bound["evaluated_triple_intervals"]
        for row in bound["clusters"]:
            lo, hi = row["outer_seconds"]
            inside = row["inner_seconds"]
            contained = [
                e
                for e in hits["events"]
                if e["bodies"] == row["bodies"]
                and (datetime.fromisoformat(e["first_tt"]) - origin).total_seconds() >= lo
                and (datetime.fromisoformat(e["last_tt"]) - origin).total_seconds() <= hi
            ]
            if len(contained) > 1:
                raise ValueError(
                    "A continuous enclosure contains multiple sampled events; inspect."
                )
            if not inside:
                uncertain_only += 1
            clusters.append(
                dict(
                    bodies=row["bodies"],
                    outer_tt=[stamp(lo), stamp(hi)],
                    inner_tt=[[stamp(a), stamp(b)] for a, b in inside],
                    duration_lower_seconds=sum(b - a for a, b in inside),
                    duration_upper_seconds=hi - lo,
                    detected=contained[0] if contained else None,
                )
            )
        detections.extend(hits["events"])
    matched = sum(c["detected"] is not None for c in clusters)
    if matched != len(detections):
        raise AssertionError("Some sampled events lie outside their continuous enclosures.")
    # The year 1500 is well inside the analytically excluded interval.
    pivot = "1500-01-01"
    previous = max(
        (c for c in clusters if c["outer_tt"][1] < pivot), key=lambda c: c["outer_tt"][1]
    )
    following = min(
        (c for c in clusters if c["outer_tt"][0] > pivot), key=lambda c: c["outer_tt"][0]
    )
    safe_gap = datetime.fromisoformat(following["outer_tt"][0]) - datetime.fromisoformat(
        previous["outer_tt"][1]
    )
    return dict(
        engine="JPL" if use_jpl else "Moshier",
        first=first,
        stop_exclusive=stop,
        evaluated_triple_intervals=evaluated,
        clusters=len(clusters),
        clusters_with_no_guaranteed_hit=uncertain_only,
        sampled_events=len(detections),
        clusters_with_sampled_event=matched,
        gap_days_approx=safe_gap.total_seconds() / 86400,
        previous=previous,
        following=following,
        all_clusters=sorted(clusters, key=lambda c: c["outer_tt"][0]),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("events", type=Path)
    p.add_argument("bounds", type=Path)
    p.add_argument("--model", choices=["jpl", "moshier", "both"], default="both")
    a = p.parse_args()
    engines = [True, False] if a.model == "both" else [a.model == "jpl"]
    print(json.dumps([study(a.events, a.bounds, j) for j in engines], indent=2))
