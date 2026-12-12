"""Re-run the later operation studies separately or together."""
import argparse
from check_tracks import audit
from ship_tracks import distances,calibration
from ship_plot import calibration as area_figure,historical
from ship_test import main as test
from progress_maps import main as register

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=['2018','2025','both'],nargs='?',default='both')
    a=p.parse_args()
    audit()
    distances()
    if a.mode!='2018':
        calibration()
        area_figure()
    if a.mode!='2025':
        register()
        test()
        historical()
