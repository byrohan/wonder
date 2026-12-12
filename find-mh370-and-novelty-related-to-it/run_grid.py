"""Read the small tables without downloads or rebuild from the source maps."""
import argparse
import subprocess
import sys
import pandas as pd
from sources import OUT

def audit():
    corners=pd.read_csv(OUT/'grid_corner.csv')
    test=pd.read_csv(OUT/'corner_distances.csv').sort_values('km')
    paths=pd.read_csv(OUT/'campaign_nearest.csv')
    ctrl=pd.read_csv(OUT/'campaign_comparison.csv')
    survey=pd.read_csv(OUT/'vessel_scores.csv')
    dates=pd.read_csv(OUT/'vessel_contacts.csv')
    assert len(corners)==972 and corners.south_m.max()<1500
    assert len(test)==137 and test.iloc[0]['rank']==7 and test.iloc[1].km>10
    print('Chart sensitivity (m)',corners.south_m.agg(['min','max']).round(1).to_dict())
    print(test.head(4).round(2).to_string(index=False))
    print(paths[(paths.campaign=='any')&paths.site.isin(['north','south'])].pivot(
          index='tolerance',columns='site',values='distance_km').round(2))
    pure=ctrl[(ctrl.tolerance==68)&(ctrl.filled==1)]
    assert len(pure)==80 and pure.km.max()<1.81
    assert len(survey)==15 and (survey.site_green_minus_red>0).all()
    assert len(dates)==34 and dates.match.sum()==25
    assert dates[dates.block=='18A'].match.sum()==3
    print('Vessel votes against 34 contact names',survey.correct.min(),survey.correct.max())

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--audit',action='store_true')
    p.add_argument('--download',action='store_true')
    args=p.parse_args()
    if not args.audit:
        if args.download:
            subprocess.run([sys.executable,'run_deep.py','--download'],check=True)
        for name in ['survey_grid','corner_check','corner_plot','vessel_check']:
            subprocess.run([sys.executable,name+'.py'],check=True)
    audit()
