"""Quick look: VIIRS I5 night image (18:54 UTC, 7 March 2014) around the last radar track and the turn south."""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import imagery

HERE = Path(__file__).resolve().parent
LAYER = "VIIRS_SNPP_Brightness_Temp_BandI5_Night"
box = [float(x) for x in sys.argv[1:5]] if len(sys.argv) >= 5 else [-2, 10, 90, 100]
out = sys.argv[5] if len(sys.argv) > 5 else "viirs_turn_overview.png"
img, (lat_n, lon_w, res) = imagery.load(LAYER, "2014-03-07", box[0], box[1], box[2], box[3])
print(img.shape, np.nanpercentile(img, [1, 25, 50, 75, 99]))
fig, ax = plt.subplots(figsize=(14, 14 * (box[1] - box[0]) / (box[3] - box[2])))
ax.imshow(img, extent=[box[2], box[3], box[0], box[1]], cmap="gray_r", vmin=np.nanpercentile(img, 2), vmax=np.nanpercentile(img, 99.5), interpolation="nearest")
# last radar position (18:22:12 UTC) and airway N571 waypoints
pts = {"VAMPI": (6.1817, 97.585), "MEKAR": (6.5083, 96.4917), "NILAM": (6.75, 95.9817), "IGOGU": (7.5167, 94.4167), "last radar": (6.578, 96.342)}
for k, (la, lo) in pts.items():
    if box[0] < la < box[1] and box[2] < lo < box[3]:
        ax.plot(lo, la, "r+", ms=10); ax.text(lo + 0.05, la + 0.05, k, color="r", fontsize=8)
ax.set_xlabel("lon E"); ax.set_ylabel("lat N"); ax.grid(alpha=0.3)
fig.savefig(HERE / "figs" / out, dpi=110, bbox_inches="tight")
