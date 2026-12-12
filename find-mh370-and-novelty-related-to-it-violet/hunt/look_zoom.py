"""Contrast-stretched zoom of a brightness-temperature image, with optional high-pass filtering."""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import ndimage
import imagery

HERE = Path(__file__).resolve().parent
layer, date = sys.argv[1], sys.argv[2]
box = [float(x) for x in sys.argv[3:7]]
out = sys.argv[7]
hp = float(sys.argv[8]) if len(sys.argv) > 8 else 0.0      # high-pass scale in pixels (0 = none)
img, _ = imagery.load(layer, date, *box)
a = img.copy()
if hp > 0:
    fill = np.where(np.isfinite(a), a, np.nanmedian(a))
    a = fill - ndimage.median_filter(fill, size=int(hp))
    vmin, vmax = -4, 2
else:
    vmin, vmax = np.nanpercentile(a, 3), np.nanpercentile(a, 99.8)
fig, ax = plt.subplots(figsize=(16, 16 * (box[1] - box[0]) / (box[3] - box[2])))
ax.imshow(a, extent=[box[2], box[3], box[0], box[1]], cmap="gray_r", vmin=vmin, vmax=vmax, interpolation="nearest")
pts = {"VAMPI": (6.1817, 97.585), "MEKAR": (6.5083, 96.4917), "NILAM": (6.75, 95.9817), "IGOGU": (7.5167, 94.4167), "radar 18:22": (6.578, 96.342)}
for k, (la, lo) in pts.items():
    if box[0] < la < box[1] and box[2] < lo < box[3]:
        ax.plot(lo, la, "r+", ms=9); ax.text(lo + 0.03, la + 0.04, k, color="r", fontsize=8)
ax.set_xlabel("lon E"); ax.set_ylabel("lat N"); ax.grid(alpha=0.25)
ax.set_title(f"{layer} {date}  {'high-pass ' + str(hp) + ' px' if hp else 'BT'}  [{vmin:.1f}, {vmax:.1f}] K", fontsize=9)
fig.savefig(HERE / "figs" / out, dpi=100, bbox_inches="tight")
print("saved", out, a.shape)
