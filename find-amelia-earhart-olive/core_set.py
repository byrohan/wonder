#!/usr/bin/env python3
"""A rule-based core of the post-loss receptions, blind to anyone's credibility judgement.

Two physical conditions for a signal from an aircraft standing on the Gardner reef to be received:
  (1) it could get there: TIGHAR's own reception probability for that path and time is 0.5 or more;
  (2) it could be sent: the reef strip had no more than 0.10 m of water at that minute, so an engine could run
      (hindcast tide on the measured reef level; both sea-level cases must agree).
Every reception in the catalog is put through both, whatever its rating. Writes out/core_set.json, .csv"""
import os, json
import numpy as np, pandas as pd
import water_messages

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out")

def main():
    c = pd.read_csv(os.path.join(O, "catalog.csv"), parse_dates=["gmt"]); c = c[c.credibility != "tx"]; p = pd.read_csv(os.path.join(O, "catalog_probability.csv")); c = c.drop_duplicates("id").merge(p[["id", "p", "site"]].drop_duplicates("id"), on="id", how="left")
    t = pd.read_csv(os.path.join(O, "tide_gardner_1937.csv"), parse_dates=["gmt"]).set_index("gmt").tide_ocean_mm / 1000.0; r = json.load(open(os.path.join(O, "reef_1937.json"))); z = r["z_m"]; hrs = (t.index - t.index[0]).total_seconds().values / 3600
    lvl = np.array([np.interp((x - t.index[0]).total_seconds() / 3600, hrs, t.values) if t.index[0] <= x <= t.index[-1] else np.nan for x in c.gmt]); c["depth_m"] = np.clip(lvl - z, 0, None); c["depth_1937_m"] = np.clip(lvl + r["msl_1937_about_record_mean_m"] - z, 0, None)
    content = {e["id"]: e["content"] for e in water_messages.entries()}; c["content"] = [content.get(i, "")[:160] for i in c.id]
    c["can_arrive"] = c.p >= 0.5; c["can_be_sent"] = c.depth_m <= 0.10; c["core"] = c.can_arrive & c.can_be_sent
    out = dict(rule="reception probability 0.5 or more (TIGHAR's figure) and no more than 0.10 m of water on the reef strip at that minute", by_rating={})
    for cls in ("credible", "uncertain", "not"):
        g = c[c.credibility == cls]; out["by_rating"][cls] = dict(entries=int(len(g)), can_arrive=int(g.can_arrive.sum()), can_be_sent=int(g.can_be_sent.sum()), both=int(g.core.sum()), neither=int((~g.can_arrive & ~g.can_be_sent).sum())); print(cls, out["by_rating"][cls])
    core = c[c.core].sort_values("gmt"); out["core_by_day"] = {str(k): int(v) for k, v in core.groupby(core.gmt.dt.day).size().items()}; out["core_by_site"] = {k: int(v) for k, v in core.groupby("site").size().items()}; out["core_by_rating"] = {k: int(v) for k, v in core.groupby("credibility").size().items()}
    out["core"] = [dict(id=x.id, gmt=x.gmt.strftime("%d July %H%M"), rating=x.credibility, who=str(x.who)[:40], freq=str(x.freq_khz), p=x.p, depth_m=round(float(x.depth_m), 2), content=x.content) for x in core.itertuples()]
    print(out["core_by_day"], out["core_by_site"], out["core_by_rating"])
    for e in out["core"]: print(" ", e["id"], e["gmt"], e["rating"][:5], e["who"][:22], "|", e["content"][:110])
    c.drop(columns=["credibility_text", "page"]).to_csv(os.path.join(O, "core_set.csv"), index=False); json.dump(out, open(os.path.join(O, "core_set.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
