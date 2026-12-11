"""Rescore frozen predictions on the independent JSH L4 and N2U adult pair."""
from collections import defaultdict
import csv
import gzip
import json
import os
import re
import shutil
import ssl
import tarfile
import urllib.request

import certifi
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score

from analyze import save_table
from fetch import ROOT, sha256
from uncertainty import bootstrap_predictions


ARCHIVE = ("https://zenodo.org/records/4763083/files/databases.tar.bz2?download=1",
           "fd87e3feedce335606df25f47c1e2f2c9517fb5ebdf2b5aff78b1373869c709e")
SI3 = ("https://www.wormwiring.org/si/SI%203%20Synapse%20lists.xlsx",
       "134e41df6a6159f79edd3514bfa37930c74646abc7f0b52bf07cbc1ccf9e17d8")
# Match a quoted SQL string or unquoted data inside one tuple. Only the three
# selected data tables are parsed. The archive is read without running SQL.
TUPLE = re.compile(r"\(((?:'(?:[^'\\]|\\.|'')*'|[^()'])*)\)(?:,|;)")


def cached(name, link):
    dest = ROOT / "cache" / name
    if dest.exists() and sha256(dest) == link[1]:
        return dest
    dest.parent.mkdir(exist_ok=True)
    part = dest.with_suffix(".part")
    ctx = ssl.create_default_context(cafile=os.environ.get("SSL_CERT_FILE") or certifi.where())
    with urllib.request.urlopen(link[0], timeout=120, context=ctx) as src, part.open("wb") as dst:
        shutil.copyfileobj(src, dst)
    if sha256(part) != link[1]:
        raise ValueError(f"Unexpected digest for {name}")
    part.replace(dest)
    return dest


def norm(name):
    return name.strip().rstrip(".").removesuffix("_old").strip("[]")


def database_counts(archive, member, end):
    images, in_region, observations = set(), set(), defaultdict(set)
    columns, audit = {}, defaultdict(int)
    for_table = None
    with tarfile.open(archive, "r:bz2") as tar, gzip.GzipFile(fileobj=tar.extractfile(member)) as sql:
        for raw in sql:
            if raw.startswith(b"CREATE TABLE"):
                table = raw.split(b"`")[1].decode()
                for_table = table if table in ("image", "object", "synapsecombined") else None
                if for_table:
                    columns[for_table] = []
            elif for_table and raw.lstrip().startswith(b"`"):
                columns[for_table].append(raw.split(b"`")[1].decode())
            elif raw.startswith(b")"):
                for_table = None
            elif raw.startswith(b"INSERT INTO"):
                prefix, data = raw.split(b" VALUES ", 1)
                table = prefix.split(b"`")[1].decode()
                if table not in columns:
                    continue
                names = columns[table]
                keys = {name: i for i, name in enumerate(names)}
                contents = data.decode("latin1").strip()
                final = 0
                for match in TUPLE.finditer(contents):
                    assert match.start() == final
                    final = match.end()
                    row = next(csv.reader([match.group(1)], quotechar="'", escapechar=chr(92)))
                    assert len(row) == len(names)
                    audit[table+"_rows"] += 1
                    if table == "image":
                        if row[keys["IMG_Series"]] in ("NR", "VC") and -1 <= int(row[keys["IMG_SectionNumber"]]) <= end:
                            images.add(row[keys["IMG_Number"]])
                    elif table == "object":
                        if row[keys["IMG_Number"]] in images:
                            in_region.add(row[keys["CON_Number"]])
                    elif row[keys["type"]] == "chemical" and row[keys["continNum"]] in in_region:
                        site = row[keys["continNum"]]
                        pre = norm(row[keys["pre"]])
                        for post in set(map(norm, row[keys["post"]].split(","))):
                            observations[pre, post].add(site)
                        audit["eligible_chemical_rows"] += 1
                assert final == len(contents)
    assert set(columns) == {"image", "object", "synapsecombined"}
    audit.update(images=len(images), region_contins=len(in_region), directed_pairs=len(observations))
    return observations, dict(audit)


def workbook_counts(path):
    df = pd.read_excel(path, sheet_name="hermaphrodite")
    df.columns = ["id", "series", "pre", "post", "type", "sections", "partners", "p1", "p2", "p3", "p4"]
    df = df.query("series=='N2U' and type=='chemical'").copy()
    observations = defaultdict(set)
    for r in df.itertuples():
        for post in set(map(norm, r.post.split(","))):
            observations[norm(r.pre), post].add(int(r.id))
    return observations, dict(rows=len(df), repeated_id_rows=int(df.id.duplicated().sum()))


def main():
    folder = ROOT / "results"
    f = pd.read_csv(folder / "pairs.csv.gz")
    p = pd.read_csv(folder / "area-predictions.csv.gz")
    ext = pd.read_csv(folder / "n2u-labels.csv.gz")
    # These geometry measurements establish coverage independently of chemical
    # labels. Their published roster check covers every candidate cell.
    coverage = pd.read_csv(folder / "held-out-geometry.csv.gz")
    for table in (p, ext, coverage):
        assert f[["pre", "post"]].equals(table[["pre", "post"]])
    for key in ("N2U", "JSH_L4"):
        touched = coverage.loc[coverage[key] > 0]
        assert set(f.pre) | set(f.post) == set(touched.pre) | set(touched.post)
    archive = cached("brittin-databases.tar.bz2", ARCHIVE)
    sources = {
        "N2U_region": database_counts(archive, "databases/adult_databases.sql.gz", 325),
        "JSH_L4_region": database_counts(archive, "databases/l4_databases.sql.gz", 500),
        "N2U_SI3_full": workbook_counts(cached("cook2019-si3.xlsx", SI3))
    }
    aligned = f[["pre", "post"]].copy()
    audits = {}
    for label, (records, audit) in sources.items():
        aligned[label] = [len(records.get((a, b), set())) for a, b in zip(f.pre, f.post)]
        audits[label] = audit
    aligned["N2U_and_JSH_region"] = np.minimum(aligned.N2U_region, aligned.JSH_L4_region)
    for t in (1, 2):
        a, b = aligned.N2U_SI3_full>=t, ext.Cook_N2U>=t
        audits[f"SI3_vs_redistributed_{t}"] = dict(both=int((a&b).sum()), only_SI3=int((a&~b).sum()),
                                                    only_redistributed=int((b&~a).sum()))
    rows = []
    for target in aligned.columns[2:]:
        for t in (1, 2):
            y = (aligned[target] >= t).astype(int).to_numpy()
            for horizon in ("early", "matched"):
                keys = ["base", "any", "mean_area"]
                scores = [p[f"p_{horizon}_{key}_{t}"].to_numpy() for key in keys]
                ap = [average_precision_score(y, s) for s in scores]
                sims = bootstrap_predictions(f, y, scores, 4000, 20261223)
                for i,j in ((0,1), (0,2), (1,2)):
                    lo, hi = np.quantile(sims[:, j]-sims[:, i], [.025, .975])
                    rows.append(dict(target=target, threshold=t, horizon=horizon, first=keys[i], second=keys[j],
                                     positives=int(y.sum()), first_AP=ap[i], second_AP=ap[j], delta_AP=ap[j]-ap[i],
                                     lo95=lo, hi95=hi))
    (folder/"mature-transfer-audit.json").write_text(json.dumps(audits, indent=2)+"\n")
    save_table(aligned, folder/"mature-transfer-labels.csv.gz")
    save_table(pd.DataFrame(rows), folder/"mature-transfer-scores.csv")
    print(json.dumps(audits, indent=2))
    print(pd.DataFrame(rows).query("target=='N2U_and_JSH_region' and threshold==1").to_string(index=False))


if __name__ == "__main__":
    main()
