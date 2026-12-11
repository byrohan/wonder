"""Cross-match a table of positions against SIMBAD (Harvard mirror) by TAP upload."""
import io
import warnings

import pandas as pd
import pyvo
from astropy.table import Table

warnings.filterwarnings("ignore")
SIMBAD_TAP = "https://simbad.harvard.edu/simbad/sim-tap"


def simbad_cone_match(df, ra="ra", dec="dec", radius_arcsec=20.0, key="source_id"):
    """Return every SIMBAD object within radius of each row of df (may be empty)."""
    svc = pyvo.dal.TAPService(SIMBAD_TAP)
    up = Table.from_pandas(df[[key, ra, dec]].rename(columns={ra: "ra_in", dec: "dec_in", key: "key_in"}))
    q = f"""SELECT u.key_in, b.main_id, b.otype, b.sp_type, b.plx_value, b.pmra AS s_pmra, b.pmdec AS s_pmdec,
       DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', u.ra_in, u.dec_in))*3600 AS sep_arcsec
FROM TAP_UPLOAD.up AS u JOIN basic AS b
  ON 1=CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', u.ra_in, u.dec_in, {radius_arcsec / 3600.0}))"""
    out = []
    step = 2000
    for i in range(0, len(up), step):
        res = svc.run_sync(q, uploads={"up": up[i : i + step]}, maxrec=200000)
        out.append(res.to_table().to_pandas())
    res = pd.concat(out, ignore_index=True) if out else pd.DataFrame()
    return res.rename(columns={"key_in": key})
