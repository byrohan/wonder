"""Draw the Jupiter-Neptune 13-gon on a tropical zodiac wheel (plain SVG, no libraries).
Shows three cycles from out/Jupiter-Neptune_helio_vertices.csv (made by longrun.py),
250 years apart, so the slow rotation (+3.2 deg/century) is visible."""
import csv, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
rows = list(csv.DictReader(open(os.path.join(HERE, "out", "Jupiter-Neptune_helio_vertices.csv"))))
SIGNS = ["Ari", "Tau", "Gem", "Can", "Leo", "Vir", "Lib", "Sco", "Sag", "Cap", "Aqu", "Pis"]
W, C, R = 640, 320, 250
def xy(lon, r):  # 0 Aries at left, counter-clockwise like a chart
    a = math.radians(180 - lon)
    return C + r * math.cos(a), C - r * math.sin(a)
out = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {W + 40}" font-family="sans-serif" font-size="13">',
       f'<rect width="{W}" height="{W + 40}" fill="#fff"/>',
       f'<circle cx="{C}" cy="{C}" r="{R}" fill="none" stroke="#999"/>',
       f'<circle cx="{C}" cy="{C}" r="{R + 30}" fill="none" stroke="#999"/>']
for i, s in enumerate(SIGNS):
    x1, y1 = xy(i * 30, R); x2, y2 = xy(i * 30, R + 30)
    out.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="#999"/>')
    tx, ty = xy(i * 30 + 15, R + 15)
    out.append(f'<text x="{tx:.1f}" y="{ty + 4:.1f}" text-anchor="middle" fill="#555">{s}</text>')
# choose cycles starting at the first vertex-0 events nearest 1560, 1810 and 2060 (830 y apart the figure has turned one full vertex spacing and looks unchanged)
starts = [i for i, r in enumerate(rows) if r["vertex"] == "0"]
colors = ["#bbbbbb", "#1f6fb4", "#d2691e"]
picked = []
for target, col in zip((1560, 1810, 2060), colors):
    i = min(starts, key=lambda i: abs(int(rows[i]["utc"][:4]) - target))
    if i + 13 <= len(rows):
        picked.append((rows[i:i + 13], col))
for k, (cyc, col) in enumerate(picked):
    pts = [xy(float(r["lon_deg"]), R) for r in cyc]
    d = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
    out.append(f'<polygon points="{d}" fill="none" stroke="{col}" stroke-width="2"/>')
    for x, y in pts:
        out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.5" fill="{col}"/>')
    out.append(f'<text x="20" y="{W + 5 + 16 * k}" fill="{col}">cycle {cyc[0]["utc"][:4]}–{cyc[-1]["utc"][:4]}</text>')
out.append(f'<text x="{C}" y="{C - 6}" text-anchor="middle" font-size="15">Jupiter–Neptune 13-gon</text>')
out.append(f'<text x="{C}" y="{C + 14}" text-anchor="middle" fill="#555">13 conjunctions ≈ 166.2 y, +3.2°/century</text>')
out.append("</svg>")
open(os.path.join(HERE, "out", "jupiter_neptune_13gon.svg"), "w").write("\n".join(out))
print("wrote out/jupiter_neptune_13gon.svg", [c[0][0]["utc"] for c in picked])
