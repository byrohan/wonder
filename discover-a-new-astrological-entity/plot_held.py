"""SVG: longitude (J2000) of every Neptune conjunction vs year, -18,000..+22,000,
for resonance-held bodies (flat bands) and a non-resonant one (Eris) for contrast.
Reads out/nbody_conjunctions.csv (nbody.py). Plain SVG, no libraries."""
import csv, os
HERE = os.path.dirname(os.path.abspath(__file__))
rows = list(csv.DictReader(open(os.path.join(HERE, "out", "nbody_conjunctions.csv"))))
SHOW = [("Huya", "#c0392b"), ("Pluto", "#1f6fb4"), ("Orcus", "#7d3c98"), ("Ixion", "#2e8b57"),
        ("Gonggong", "#d4880f"), ("Eris", "#999999")]
W, H, L, R, T, B = 900, 520, 60, 150, 20, 50
x = lambda y: L + (y + 18000) / 40000 * (W - L - R)
yy = lambda lon: T + (360 - lon) / 360 * (H - T - B)
o = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" font-family="sans-serif" font-size="12">',
     f'<rect width="{W}" height="{H}" fill="#fff"/>']
for lon in range(0, 361, 30):
    o.append(f'<line x1="{L}" x2="{W - R}" y1="{yy(lon):.1f}" y2="{yy(lon):.1f}" stroke="#eee"/>')
    o.append(f'<text x="{L - 6}" y="{yy(lon) + 4:.1f}" text-anchor="end" fill="#666">{lon}°</text>')
for yr in range(-15000, 22001, 5000):
    o.append(f'<line x1="{x(yr):.1f}" x2="{x(yr):.1f}" y1="{T}" y2="{H - B}" stroke="#eee"/>')
    o.append(f'<text x="{x(yr):.1f}" y="{H - B + 16}" text-anchor="middle" fill="#666">{yr}</text>')
o.append(f'<text x="{(L + W - R) / 2}" y="{H - 8}" text-anchor="middle" fill="#333">year</text>')
o.append(f'<text x="14" y="{H / 2}" transform="rotate(-90 14 {H / 2})" text-anchor="middle" fill="#333">conjunction longitude with Neptune (J2000 ecliptic)</text>')
for k, (name, col) in enumerate(SHOW):
    pts = [(float(r["year"]), float(r["lon_J2000_deg"])) for r in rows if r["body"] == name]
    for a, b in pts:
        if -18000 <= a <= 22000:
            o.append(f'<circle cx="{x(a):.1f}" cy="{yy(b):.1f}" r="2.2" fill="{col}"/>')
    o.append(f'<circle cx="{W - R + 18}" cy="{T + 12 + 20 * k}" r="5" fill="{col}"/>')
    o.append(f'<text x="{W - R + 28}" y="{T + 16 + 20 * k}" fill="#333">{name}{" (not resonant)" if name == "Eris" else ""}</text>')
o.append("</svg>")
open(os.path.join(HERE, "out", "held_points.svg"), "w").write("\n".join(o))
print("wrote out/held_points.svg")
