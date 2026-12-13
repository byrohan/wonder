"""The 1940 bones: how much do three bone lengths say?

In 1940 part of a skeleton was found on Gardner. Dr D. W. Hoodless measured
three long bones in 1941 (left humerus 32.4 cm, right radius 24.5 cm, right
tibia 37.2 cm) and called the skeleton male. The bones are lost. Jantz (2018,
Forensic Anthropology 1(2)) estimated Earhart's own lengths from a photograph
(humerus 321.1 mm, radius 243.7 mm) and from her trousers and height (tibia
372 mm), found her closer to the bones than 99% of 2,776 reference skeletons,
and turned that rank into a likelihood ratio of 84 to 154.

That ratio puts 1 in the numerator: it takes for granted that her estimate
would land that close if the bones were hers. The paper's own tibia
regressions carry standard errors of 8.53 and 12.50 mm, and it gives no error
for the two arm bones, which were read through a shirt sleeve. This script

  1. repeats the rank test on a public skeleton dataset (Goldman, 1,538
     individuals), and
  2. redoes the likelihood ratio with the estimation error left in, against
     men and women separately, and
  3. asks what the bone lengths say about sex, and how often one of the men
     lost from the SS Norwich City (wrecked on Gardner in 1929; eight bodies
     never found) would be as close as her estimate.

Writes out/bones.json and out/bones.png.
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data", "goldman")
OUT = os.path.join(HERE, "out")
# The author's own page (web.utk.edu/~auerbach/GOLD.htm) refused connections
# on 12 December 2026; this is the Internet Archive's copy of the same file.
URL = "https://web.archive.org/web/2023id_/https://web.utk.edu/~auerbach/Goldman.csv"

URL_HOWELL = "https://web.archive.org/web/2023id_/https://web.utk.edu/~auerbach/Howell.csv"

BONES = np.array([324.0, 245.0, 372.0])      # Hoodless 1941: humerus, radius, tibia (mm)
BONES_JANTZ = np.array([325.0, 245.0, 372.0])  # as used in Jantz 2018
EARHART = np.array([321.1, 243.7, 372.0])    # Jantz 2018 estimates
SE_TIBIA = {"inseam regression": 8.53, "stature regression": 12.50}  # Jantz 2018, mm
SE_ARM = [3.0, 5.0, 10.0, 15.0]              # not given in the paper; a range
SE_HOODLESS = 2.0                            # rounding to the mm plus technique
RNG = np.random.default_rng(1937)

EUROPE = ("Germany", "Austria", "England, United Kingdom", "Italy", "Belgium",
          "Scotland, United Kingdom", "France", "Russia")
# Men of the Hamann-Todd collection (Cleveland) born in Europe in the 19th
# century: the nearest thing in the file to a British merchant crew of 1929.
HT = "Hamann-Todd"
NILE = ("Egypt", "Sudan")   # a loose stand-in for the Yemeni firemen


def load():
    os.makedirs(DATA, exist_ok=True)
    path = os.path.join(DATA, "Goldman.csv")
    if not os.path.exists(path):
        r = requests.get(URL, headers={"User-Agent": "research-script/1.0"}, timeout=120)
        r.raise_for_status()
        with open(path, "wb") as f:
            f.write(r.content)
    g = pd.read_csv(path, low_memory=False, encoding="latin-1")
    g = g[g.Sex.isin(["0", "1"])].copy()
    g["sex"] = np.where(g.Sex == "0", "M", "F")     # Goldman codes 0 = male
    for c in ("LHML", "RHML", "LRML", "RRML", "LTML", "RTML"):
        g[c] = pd.to_numeric(g[c], errors="coerce")
    # the side Hoodless had, else the other side
    g["hum"] = g.LHML.fillna(g.RHML)
    g["rad"] = g.RRML.fillna(g.LRML)
    g["tib"] = g.RTML.fillna(g.LTML)
    g = g.dropna(subset=["hum", "rad", "tib"])
    g["europe"] = g.Location.isin(EUROPE) | g.NOTE.fillna("").str.contains(HT)
    g["ht"] = g.NOTE.fillna("").str.contains(HT)
    g["nile"] = g.Location.isin(NILE)
    return g


def pooled_cov(g):
    """Within-group covariance, groups = sex x sample, samples of 8 or more."""
    num = np.zeros((3, 3))
    dof = 0
    for _, s in g.groupby(["sex", "NOTE"]):
        if len(s) >= 8:
            x = s[["hum", "rad", "tib"]].values
            num += np.cov(x.T) * (len(x) - 1)
            dof += len(x) - 1
    return num / dof


def maha(x, y, si):
    d = np.atleast_2d(x) - y
    return np.sqrt(np.einsum("ij,jk,ik->i", d, si, d))


def mvn_pdf(x, mean, cov):
    d = x - mean
    return float(np.exp(-0.5 * d @ np.linalg.solve(cov, d))
                 / np.sqrt((2 * np.pi) ** 3 * np.linalg.det(cov)))


def skull():
    """Hoodless's four skull measurements against Howells' craniometric samples.

    Length 182, breadth 137, orbit height 33.5, orbit breadth 38.5 mm. How
    Hoodless took the orbit breadth is unknown; Howells' OBB runs from dacryon.
    """
    path = os.path.join(DATA, "Howell.csv")
    if not os.path.exists(path):
        r = requests.get(URL_HOWELL, headers={"User-Agent": "research-script/1.0"}, timeout=120)
        r.raise_for_status()
        with open(path, "wb") as f:
            f.write(r.content)
    h = pd.read_csv(path, encoding="latin-1")
    cols = ["GOL", "XCB", "OBH", "OBB"]
    h = h.dropna(subset=cols)
    h = h[(h[cols] > 0).all(axis=1)]
    x0 = np.array([182.0, 137.0, 33.5, 38.5])
    num = np.zeros((4, 4))
    dof = 0
    means = {}
    for (pop, sex), s in h.groupby(["Population", "Sex"]):
        x = s[cols].values.astype(float)
        num += np.cov(x.T) * (len(x) - 1)
        dof += len(x) - 1
        means[(pop.strip(), sex)] = (x.mean(axis=0), len(x))
    S = num / dof
    Si = np.linalg.inv(S)
    rows = []
    for (pop, sex), (m, n) in means.items():
        d = x0 - m
        rows.append({"group": pop, "sex": sex, "n": n, "d2": float(d @ Si @ d)})
    tot = sum(np.exp(-0.5 * r["d2"]) for r in rows)
    for r in rows:
        r["posterior_pct"] = round(100 * np.exp(-0.5 * r["d2"]) / tot, 1)
        r["d2"] = round(r["d2"], 2)
    rows.sort(key=lambda r: r["d2"])
    pm = sum(r["posterior_pct"] for r in rows if r["sex"] == "M")
    return {"measurements_mm": x0.tolist(), "n_groups": len(rows), "groups": rows,
            "posterior_male_pct_equal_priors": round(pm, 1)}


def main():
    os.makedirs(OUT, exist_ok=True)
    g = load()
    X = g[["hum", "rad", "tib"]].values
    S = pooled_cov(g)
    Si = np.linalg.inv(S)
    res = {"n_reference": int(len(g)), "n_male": int((g.sex == "M").sum()),
           "n_female": int((g.sex == "F").sum()),
           "bones_mm": BONES.tolist(), "earhart_estimate_mm": EARHART.tolist(),
           "within_group_sd_mm": np.sqrt(np.diag(S)).round(1).tolist(),
           "within_group_corr": (S / np.sqrt(np.outer(np.diag(S), np.diag(S)))).round(3).tolist()}

    groups = {
        "everyone (the paper's comparison)": g.sex.isin(["M", "F"]),
        "all men": g.sex == "M",
        "all women": g.sex == "F",
        "European men": (g.sex == "M") & g.europe,
        "European women": (g.sex == "F") & g.europe,
        "European-born men, Cleveland (19th c.)": (g.sex == "M") & g.ht,
        "Nile valley men (Egypt, Sudan)": (g.sex == "M") & g.nile,
    }

    # 1. the rank test, as in the paper --------------------------------------
    rank = {}
    for label, b in (("Hoodless 324", BONES), ("Jantz 325", BONES_JANTZ)):
        D = maha(X, b, Si)
        dE = float(maha(EARHART, b, Si)[0])
        row = {"earhart_distance": round(dE, 3),
               "closer_than_her_all": int((D <= dE).sum()),
               "share_closer_all_pct": round(100 * (D <= dE).mean(), 2)}
        for k, m in groups.items():
            row[k] = {"n": int(m.sum()), "closer": int((D[m.values] <= dE).sum()),
                      "share_pct": round(100 * (D[m.values] <= dE).mean(), 2)}
        rank[label] = row
    res["rank_test"] = rank

    D = maha(X, BONES, Si)
    dE = float(maha(EARHART, BONES, Si)[0])

    # 2. the likelihood ratio with the estimation error left in ---------------
    lr = []
    n_mc = 400_000
    for tib_label, st in SE_TIBIA.items():
        for sa in SE_ARM:
            sd = np.sqrt(np.array([sa, sa, st]) ** 2 + SE_HOODLESS ** 2)
            cov_e = np.diag(sd ** 2)
            # chance her estimate lands as close as it did, if the bones are hers
            draws = RNG.normal(0, sd, size=(n_mc, 3))
            p_same = float((maha(draws, np.zeros(3), Si) <= dE).mean())
            row = {"tibia_se_mm": st, "tibia_method": tib_label, "arm_se_mm": sa,
                   "p_this_close_if_hers_pct": round(100 * p_same, 2)}
            num = mvn_pdf(BONES, EARHART, cov_e)
            xe = X[groups["European men"].values]
            xn = X[groups["Nile valley men (Egypt, Sudan)"].values]
            f_e = mvn_pdf(BONES, xe.mean(axis=0), np.cov(xe.T))
            f_n = mvn_pdf(BONES, xn.mean(axis=0), np.cov(xn.T))
            # Earhart against the eight men never found, each given the same
            # prior chance as her of being the person under the tree
            row["odds_earhart_vs_eight_lost_men"] = round(num / (3 * f_e + 5 * f_n), 2)
            for k, m in groups.items():
                xs = X[m.values]
                p_rand = max(float((D[m.values] <= dE).mean()), 0.5 / len(xs))
                # the group's own spread where it is large enough to estimate
                dens = mvn_pdf(BONES, xs.mean(axis=0), np.cov(xs.T) if len(xs) >= 50 else S)
                row[k] = {"lr_rank": round(p_same / p_rand, 1),
                          "lr_density": round(num / dens, 1)}
            lr.append(row)
    res["likelihood_ratio"] = lr
    res["lr_paper"] = {"numerator_assumed": 1.0, "lr_low": 84, "lr_high": 154}

    # 3. sex from the three lengths; the Norwich City men ---------------------
    sexrow = {}
    for label, mm, mf in (("all samples", groups["all men"], groups["all women"]),
                          ("Europeans", groups["European men"], groups["European women"])):
        fm = mvn_pdf(BONES, X[mm.values].mean(axis=0), S)
        ff = mvn_pdf(BONES, X[mf.values].mean(axis=0), S)
        xm, xf = X[mm.values], X[mf.values]
        sexrow[label] = {
            "male_mean_mm": xm.mean(axis=0).round(1).tolist(),
            "female_mean_mm": xf.mean(axis=0).round(1).tolist(),
            "density_ratio_male_to_female": round(fm / ff, 1),
            "p_male_equal_priors_pct": round(100 * fm / (fm + ff), 1),
            "women_with_all_three_at_least_as_long_pct":
                round(100 * (xf >= BONES - 0.01).all(axis=1).mean(), 2),
            "men_with_all_three_at_least_as_long_pct":
                round(100 * (xm >= BONES - 0.01).all(axis=1).mean(), 2),
            "bones_z_in_men": ((BONES - xm.mean(axis=0)) / xm.std(axis=0, ddof=1)).round(2).tolist(),
            "bones_z_in_women": ((BONES - xf.mean(axis=0)) / xf.std(axis=0, ddof=1)).round(2).tolist(),
        }
    res["sex_from_lengths"] = sexrow

    pe = float((D[groups["European men"].values] <= dE).mean())
    pn = float((D[groups["Nile valley men (Egypt, Sudan)"].values] <= dE).mean())
    pa = float((D[groups["all men"].values] <= dE).mean())
    res["norwich_city"] = {
        "unrecovered_men": {"Powell (TIGHAR paper)": "11 dead, 3 buried, 8 never found (3 European, 5 Arab firemen)",
                            "Jantz 2018": "2 British and 5 Yemeni unaccounted for"},
        "p_one_man_as_close_as_her_estimate_pct": {"European": round(100 * pe, 2),
                                                   "Nile valley": round(100 * pn, 2),
                                                   "any man": round(100 * pa, 2)},
        "p_at_least_one_of_8_pct": round(100 * (1 - (1 - pe) ** 3 * (1 - pn) ** 5), 1),
        "p_at_least_one_of_7_pct": round(100 * (1 - (1 - pe) ** 2 * (1 - pn) ** 5), 1),
    }

    res["skull"] = skull()

    with open(os.path.join(OUT, "bones.json"), "w") as f:
        json.dump(res, f, indent=1)

    # figure ---------------------------------------------------------------
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    bins = np.linspace(0, 8, 41)
    ax[0].hist(D[(g.sex == "M").values], bins=bins, alpha=0.6, label="men (%d)" % (g.sex == "M").sum(), color="#3b6ea5")
    ax[0].hist(D[(g.sex == "F").values], bins=bins, alpha=0.6, label="women (%d)" % (g.sex == "F").sum(), color="#c46a3a")
    ax[0].axvline(dE, color="k", lw=1.2)
    ax[0].text(dE + 0.1, ax[0].get_ylim()[1] * 0.92, "Earhart estimate", fontsize=8)
    ax[0].set_xlabel("distance from the 1940 bones (Mahalanobis)")
    ax[0].set_ylabel("skeletons")
    ax[0].set_title("The paper's test: she is closer than almost everyone")
    ax[0].legend(frameon=False, fontsize=8)
    for sa, c in zip((3.0, 5.0, 10.0, 15.0), ("#1b7837", "#5aae61", "#d6604d", "#b2182b")):
        sd = np.sqrt(np.array([sa, sa, 8.53]) ** 2 + SE_HOODLESS ** 2)
        d = maha(RNG.normal(0, sd, size=(100_000, 3)), np.zeros(3), Si)
        ax[1].hist(d, bins=np.linspace(0, 4, 81), histtype="step", color=c, density=True,
                   label="arm error %.0f mm" % sa)
    ax[1].axvline(dE, color="k", lw=1.2)
    ax[1].set_xlabel("distance of her estimate from her own bones")
    ax[1].set_ylabel("density")
    ax[1].set_title("If the bones are hers: how close should the estimate be?")
    ax[1].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "bones.png"), dpi=130)

    # print ------------------------------------------------------------------
    print("reference skeletons with all three bones:", len(g), "(men %d, women %d)"
          % ((g.sex == "M").sum(), (g.sex == "F").sum()))
    print("within-group SD (mm):", res["within_group_sd_mm"])
    for label, row in rank.items():
        print("\nrank test, humerus as", label, " Earhart distance", row["earhart_distance"],
              " closer than her:", row["closer_than_her_all"], "of", len(g),
              "(%.2f%%)" % row["share_closer_all_pct"])
        for k in groups:
            print("   %-42s n %4d  closer %3d  %.2f%%" % (k, row[k]["n"], row[k]["closer"], row[k]["share_pct"]))
    print("\nlikelihood ratio with error (rank form | density form)")
    for row in lr:
        print(" tibia SE %5.2f arm SE %4.1f  P(this close | hers) %5.2f%%  " % (
            row["tibia_se_mm"], row["arm_se_mm"], row["p_this_close_if_hers_pct"]) +
            "  ".join("%s %s|%s" % (k.split(",")[0][:14], row[k]["lr_rank"], row[k]["lr_density"]) for k in groups)
            + "  odds vs 8 men %s" % row["odds_earhart_vs_eight_lost_men"])
    print("\nsex from the three lengths:")
    print(json.dumps(sexrow, indent=1))
    print(json.dumps(res["norwich_city"], indent=1))
    sk = res["skull"]
    print("\nskull (4 measurements) against %d Howells groups; P(male) %.1f%%" % (
        sk["n_groups"], sk["posterior_male_pct_equal_priors"]))
    for r in sk["groups"][:12]:
        print("   %-10s %s  n %3d  D2 %5.2f  posterior %4.1f%%" % (r["group"], r["sex"], r["n"], r["d2"], r["posterior_pct"]))
    for r in sk["groups"]:
        if r["group"] in ("NORSE", "ZALAVAR", "BERG", "EGYPT", "MOKAPU", "MORIORI", "EASTER I", "GUAM"):
            print("   . %-10s %s  D2 %5.2f  posterior %4.1f%%" % (r["group"], r["sex"], r["d2"], r["posterior_pct"]))


if __name__ == "__main__":
    main()
