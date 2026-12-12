"""Compute the southern comparison after downloading the four TIFFs."""
import argparse
import subprocess
import sys
import pandas as pd
from sources import OUT

def audit():
    f=pd.read_csv(OUT/'deep_fill.csv')
    r=pd.read_csv(OUT/'deep_shift.csv')
    z=pd.read_csv(OUT/'deep_totals.csv')
    g=f[f.is_south==1].iloc[0]
    assert len(f)==z[z.min_pixels==400].components.iloc[0]
    assert (f.pixels>=400).all()
    assert g.unfilled==g.pixels==34228 and g.auv==0 and g.native_rank==7
    assert f.nearest_other_zero_m.max()==g.nearest_other_zero_m
    assert f.unfilled.max()==g.unfilled
    assert (r[r.native_rank!=7].min_fraction>.996).all()
    assert r[r.native_rank==7].max_fraction.iloc[0]==0
    assert ((f[f.native_rank<=17].auv/f[f.native_rank<=17].pixels)>=.999).sum()==16
    for s in z[z.min_pixels>=400].itertuples():
        q=f[f.pixels>=s.min_pixels]
        assert len(q)==s.components and q.pixels.sum()==s.pixels and q.unfilled.sum()==s.unfilled
    print('Deep-tow components:',z.iloc[0].components,'native pixel count:',z.iloc[0].pixels)
    print('Southern blank:',g.pixels,'pixels, nearest other blank (m):',g.nearest_other_zero_m)
    print(f.head(18)[['native_rank','km2','arc_nm','pixels','auv','unfilled','filled_fraction']].round(5).to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--audit',action='store_true')
    p.add_argument('--download',action='store_true')
    args=p.parse_args()
    if not args.audit:
        if args.download:
            subprocess.run([sys.executable,'fetch_sonar.py'],check=True)
        for code in ['deep_gaps.py','deep_fill.py','deep_check.py','deep_plot.py']:
            subprocess.run([sys.executable,code],check=True)
    audit()
