"""Apply the frozen pilot detector to 12 additional legs with known wrecks."""

import benchmark
from fetch import CACHE, catalog, download, get, NMS, QUERY, UKHO, WRECK
from pilot import summarize
import scan

SURVEYS = "CE20_02 CV12_01 CV12_03 CV13_02 CV16_04 CV18_01 CV18_03 CV21_01 KRY18_01 KRY21_03 TC25_01 TC25_03".split()


if __name__ == "__main__":
    legs=catalog()
    get("gsi.zip", WRECK)
    get("nms.json", NMS, dict(QUERY, orderByFields="OBJECTID", resultRecordCount=4000))
    get("wrecks.raw", UKHO)
    for s in SURVEYS:
        download(legs,"GRID_URL",s)
        scan.run(s)
    benchmark.run(SURVEYS)
    summarize(SURVEYS)
