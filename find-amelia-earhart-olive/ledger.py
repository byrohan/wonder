#!/usr/bin/env python3
"""A ledger: every test in this folder that bears on Gardner against a sea ending, multiplied out.

This is a synthesis, not a measurement.  Each line is one thing that is known, with the chance of it under
each account.  Where a section of the README measured the chance, the line carries that range and says so.
Where nothing measures it, the line carries a wide judged range and says that instead.  Every range is
sampled log-uniformly 200,000 times and the lines are multiplied, so the answer comes out as a spread, and
the script reports which lines move it.

Four accounts of 2 July 1937:

  S    came down at sea within reach of Howland that morning (sections 53 to 69)
  L    turned down the line for the Phoenix Islands and ran out of fuel on the way
  G1   reached Gardner, landed on the reef with an engine still usable, and sent radio calls for days
       (the published Gardner hypothesis)
  G2   reached Gardner but wrecked the aircraft in the water there; survivors ashore, no radio

    python3 ledger.py       # writes out/ledger.json and out/ledger.png
"""
import json
import os

import numpy as np

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
N = 200000

# name: (low, high, kind, basis).  kind "measured": the range comes from a section's own numbers.
# kind "judged": nothing here measures it; the range is wide on purpose.
LINES = {
    "turned for Gardner at all": (0.10, 0.50, "judged",
        "her last message says she was running north and south on the line; no message speaks of leaving"),
    "of those, turned early (on meeting the line) and not after the 2013 message": (0.2, 0.8, "judged",
        "the 2013 message was logged at full strength, which an early turn has to explain"),
    "early turn: fuel reaches Gardner": (0.60, 0.75, "measured", "section 6: 68%"),
    "late turn: fuel reaches Gardner": (0.22, 0.36, "measured", "section 6: 29%"),
    "early turn: strength 5 at 2013 after strength 4 at 1815": (0.25, 0.45, "measured", "section 14: a third pass; looser with an unsteady link, section 27"),
    "late turn: the same": (0.85, 0.95, "measured", "section 14: nine in ten"),
    "early turn: reef lets her land with an engine left": (0.02, 0.40, "measured",
        "sections 13, 14, 22: reef bare in 0 to 13% of arrivals; median water 0.12 to 0.25 m, which noses over 60 to 97%"),
    "late turn: the same": (0.0006, 0.03, "measured", "sections 13, 22: usable reef in at most 0.06%; water 0.20 to 0.52 m noses over 97% or more"),
    "wrecked in the water at Gardner, someone gets ashore": (0.3, 0.8, "judged", "a nose-over at 50 kt in half a metre of water, 200 m from a beach"),
    "silent on 6210 all the way to Gardner": (0.007, 0.5, "measured",
        "section 57: 0.7% if she called as she had been; the top of the range allows a transmitter that did not work on 6210 at all"),
    "silent after 2013 in a sea ending": (0.7, 0.9, "measured", "section 56: 68 to 81% are down by 2115; still flying, the silence has an 18% chance"),
    "G1: fuel to run an engine for the hours on the air": (0.30, 0.80, "measured", "section 28"),
    "radio record of 2 to 7 July, G1 against no aircraft transmitting": (0.5, 30.0, "judged",
        "for: the 281 message matches Gardner's latitude (2 to 8% by chance, section 15) and the bearings fit Gardner best with one set aside (29). "
        "against: half the credible receptions had under 1% chance of being heard (17), they follow the searchers' own calls (21), the direction "
        "finder could not tell the Itasca from Gardner (43), and the words of 281 were on the air that hour (48, 51)"),
    "G1: aircraft gone and nobody seen on 9 July": (0.01, 0.20, "judged",
        "sections 19, 33, 37, 47: at most 0.6 m of water on the reef at the flyover; 35 to 37 hours of smooth sea to remove an aircraft that had run an engine two days before; three aircraft circling"),
    "G2: wreck and survivors not seen on 9 July": (0.05, 0.40, "judged", "a broken aircraft awash is easier to miss than a whole one; people on the beach are not"),
    "signs of recent habitation reported, Gardner against not": (1.0, 3.0, "judged", "Lambrecht's report; the island had been worked and wrecked on before"),
    "bones of 1940, Earhart against someone else": (0.3, 12.0, "measured",
        "section 44: the 2018 ratio of 84 to 154 falls to 1 to 12 once the error in her estimated bone lengths is carried; the examining doctor called them a man's"),
    "objects at the camp site, Gardner against not": (1.0, 10.0, "judged", "section 46, from the published record: a woman's things of the 1930s; the sextant box is accounted for"),
    "no aircraft found at Gardner in thirty years of looking": (0.2, 0.6, "judged", "section 11: the slope below the reef falls at 35 to 41 degrees to 1,000 m and little of it is mapped"),
    "G2: the same, for a wreck in the shallows": (0.1, 0.5, "judged", "wreckage that never left the reef flat or lagoon has been looked for far harder"),
    "no aircraft found by sonar near Howland": (0.63, 0.70, "measured", "section 69: the sonar's chance was 30 to 37%"),
}


def draw(rng):
    return {k: np.exp(rng.uniform(np.log(lo), np.log(hi), N)) for k, (lo, hi, _, _) in LINES.items()}


def weights(d, drop=None):
    """Unnormalised weight of each account.  `drop` names one line to leave out (set to 1 on both sides)."""
    g = lambda k: np.ones(N) if k == drop else d[k]
    a = d["turned for Gardner at all"]
    e = d["of those, turned early (on meeting the line) and not after the 2013 message"]
    reach_e, reach_l = d["early turn: fuel reaches Gardner"], d["late turn: fuel reaches Gardner"]
    str_e, str_l = g("early turn: strength 5 at 2013 after strength 4 at 1815"), g("late turn: the same")
    land_e, land_l = d["early turn: reef lets her land with an engine left"], d["late turn: the same"]
    quiet_g, quiet_s = g("silent on 6210 all the way to Gardner"), g("silent after 2013 in a sea ending")
    bones = g("bones of 1940, Earhart against someone else")
    things = g("objects at the camp site, Gardner against not")
    hab = g("signs of recent habitation reported, Gardner against not")
    arrive_e, arrive_l = a * e * reach_e * str_e, a * (1 - e) * reach_l * str_l
    S = (1 - a) * quiet_s * g("no aircraft found by sonar near Howland")
    L = (a * e * (1 - reach_e) * str_e + a * (1 - e) * (1 - reach_l) * str_l) * quiet_g
    G1 = ((arrive_e * land_e + arrive_l * land_l) * quiet_g * g("G1: fuel to run an engine for the hours on the air")
          * g("radio record of 2 to 7 July, G1 against no aircraft transmitting") * g("G1: aircraft gone and nobody seen on 9 July")
          * hab * bones * things * g("no aircraft found at Gardner in thirty years of looking"))
    G2 = ((arrive_e * (1 - land_e) + arrive_l * (1 - land_l)) * d["wrecked in the water at Gardner, someone gets ashore"] * quiet_g
          * g("G2: wreck and survivors not seen on 9 July") * hab * bones * things * g("G2: the same, for a wreck in the shallows"))
    w = np.array([S, L, G1, G2])
    return w / w.sum(0)


def q(v):
    return [round(float(x), 4) for x in np.percentile(v, [5, 25, 50, 75, 95])]


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rng = np.random.default_rng(1937)
    d = draw(rng)
    p = weights(d)
    names = ["S: sea near Howland", "L: sea, on the way down the line", "G1: Gardner, reef landing and radio", "G2: Gardner, wrecked there, no radio"]
    gard = p[2] + p[3]
    res = dict(draws=N, note="a synthesis with judged ranges where nothing is measured; not a measurement",
               share_5_25_50_75_95={n: q(p[i]) for i, n in enumerate(names)}, gardner_either_way=q(gard),
               share_of_draws_with_gardner_over_half=round(float((gard > 0.5).mean()), 4),
               share_of_draws_with_gardner_over_a_tenth=round(float((gard > 0.1).mean()), 4),
               lines={k: dict(low=lo, high=hi, kind=kind, basis=basis) for k, (lo, hi, kind, basis) in LINES.items()}, leave_one_out={})
    base = float(np.median(gard))
    for k in ("early turn: strength 5 at 2013 after strength 4 at 1815", "silent on 6210 all the way to Gardner",
              "radio record of 2 to 7 July, G1 against no aircraft transmitting", "G1: aircraft gone and nobody seen on 9 July",
              "G2: wreck and survivors not seen on 9 July", "bones of 1940, Earhart against someone else", "objects at the camp site, Gardner against not",
              "no aircraft found at Gardner in thirty years of looking", "no aircraft found by sonar near Howland"):
        res["leave_one_out"][k] = round(float(np.median(weights(d, drop=k)[2:].sum(0))), 4)
    # every judged line at the end of its range that favours Gardner, the measured ones as drawn
    fav = dict(d)
    for k, (lo, hi, kind, _) in LINES.items():
        if kind == "judged":
            best = lo if k.startswith("of those") else hi
            fav[k] = np.full(N, best)
    pf = weights(fav)
    res["judged_lines_all_at_their_most_favourable_to_gardner"] = dict(gardner_either_way=q(pf[2] + pf[3]), G1=q(pf[2]), G2=q(pf[3]))
    json.dump(res, open(os.path.join(O, "ledger.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != "lines"}, indent=1))
    fig, ax = plt.subplots(1, 2, figsize=(15, 5.5))
    bins = np.linspace(-5, 0, 80)
    for i, (n, c) in enumerate(zip(names, ("tab:blue", "tab:cyan", "tab:red", "tab:orange"))):
        ax[0].hist(np.log10(np.clip(p[i], 1e-5, 1)), bins=bins, histtype="step", color=c, lw=1.5, label="%s (median %.1f%%)" % (n, 100 * np.median(p[i])))
    ax[0].set_xticks(range(-5, 1))
    ax[0].set_xticklabels(["0.001%", "0.01%", "0.1%", "1%", "10%", "100%"])
    ax[0].set_xlabel("share of the four accounts, over 200,000 draws of every line")
    ax[0].set_ylabel("draws")
    ax[0].legend(fontsize=8, loc="upper left")
    ax[0].set_title("where each account ends up")
    ks = list(res["leave_one_out"])
    vals = [res["leave_one_out"][k] for k in ks]
    ax[1].barh(range(len(ks)), [100 * v for v in vals], color=["tab:red" if v > base else "tab:blue" for v in vals])
    ax[1].axvline(100 * base, color="k", lw=0.8)
    ax[1].set_yticks(range(len(ks)))
    ax[1].set_yticklabels([k[:58] for k in ks], fontsize=7.5)
    ax[1].set_xscale("log")
    ax[1].set_xlabel("Gardner's median share, %, with that one line left out (black: all lines in)")
    ax[1].set_title("which lines carry the weight")
    fig.suptitle("A ledger of the tests in this folder: a synthesis with judged ranges, not a measurement", fontsize=10)
    plt.tight_layout()
    plt.savefig(os.path.join(O, "ledger.png"), dpi=100)


if __name__ == "__main__":
    main()
