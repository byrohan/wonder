"""Check proximity to mapped Irish offshore wells."""
import json

import pandas as pd

from fetch import get
from inventories import project

WELLS = "https://services2.arcgis.com/9g6TNz2FCkMRX6Tw/arcgis/rest/services/GSRO_Offshore_Data/FeatureServer/1/query"


def wells():
    source = get("wells.json", WELLS, dict(where="1=1",outFields="*",outSR=4326,
                                           returnGeometry="true",f="json"))
    items=json.loads(source.read_bytes())["features"]
    return project(pd.DataFrame(f['geometry'] for f in items),'x','y')
