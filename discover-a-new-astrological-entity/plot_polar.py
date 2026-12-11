"""Polar SVG of Neptune conjunction points over 200,000 years (REBOUND run,
out/rebound_conj_100000.csv): angle = J2000 ecliptic longitude (0 deg = J2000
equinox at the left, counter-clockwise), radius = time from -100,000 (inner)
to +100,000 years (outer). A held point is a thin spoke."""
import csv, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
rows = list(csv.DictReader(open(os.path.join(HERE, "out", "rebound_conj_100000.csv"))))
SHOW = [("15875", "1996 TP66", "#c0392b"), ("689790", "2013 MR18", "#e67e22"), ("38628", "Huya", "#1f6fb4"),
        ("Pluto", "Pluto", "#7d3c98"), ("136199", "Eris (not resonant)", "#aaaaaa")]
W, C, R0, R1 = 700, 350, 60, 300
out = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {W + 30}" font-family="sans-serif" font-size="12">',
       f'<rect width="{W}" height="{W + 30}" fill="#fff"/>']
for r in (R0, (R0 + R1) / 2, R1):
    out.append(f'<circle cx="{C}" cy="{C}" r="{r}" fill="none" stroke="#ddd"/>')
for k in range(12):
    a = math.radians(180 - 30 * k)
    out.append(f'<line x1="{C + R0 * math.cos(a):.1f}" y1="{C - R0 * math.sin(a):.1f}" x2="{C + R1 * math.cos(a):.1f}" y2="{C - R1 * math.sin(a):.1f}" stroke="#eee"/>')
    out.append(f'<text x="{C + (R1 + 16) * math.cos(a):.1f}" y="{C - (R1 + 16) * math.sin(a) + 4:.1f}" text-anchor="middle" fill="#777">{30 * k}°</text>')
order = [s for s in SHOW[::-1]]
for key, label, col in order:
    for r in rows:
        if r["body"] != key:
            continue
        y, L = float(r["year"]), float(r["lon_J2000_deg"])
        rad = R0 + (y + 100000) / 200000 * (R1 - R0)
        a = math.radians(180 - L)
        out.append(f'<circle cx="{C + rad * math.cos(a):.1f}" cy="{C - rad * math.sin(a):.1f}" r="1.6" fill="{col}"/>')
for k, (key, label, col) in enumerate(SHOW):
    out.append(f'<circle cx="20" cy="{W - 70 + 16 * k}" r="5" fill="{col}"/><text x="30" y="{W - 66 + 16 * k}" fill="#333">{label}</text>')
out.append(f'<text x="{C}" y="{C - 6}" text-anchor="middle" font-size="13">Neptune conjunction points</text>')
out.append(f'<text x="{C}" y="{C + 10}" text-anchor="middle" fill="#666">inner −100 ky · outer +100 ky</text>')
out.append(f'<text x="{C}" y="{W + 20}" text-anchor="middle" fill="#666">angle: J2000 ecliptic longitude (star-fixed)</text>')
out.append("</svg>")
open(os.path.join(HERE, "out", "held_points_polar.svg"), "w").write("\n".join(out))
print("wrote out/held_points_polar.svg")
