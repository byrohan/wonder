"""Shared geometry, places and the flight timeline (all times GMT, 2 July 1937)."""
import numpy as np

NM = 1852.0
R_NM = 3440.065  # mean earth radius in nautical miles

PLACES = {  # lat, lon (east positive, 0-360)
    "Lae": (-6.7317, 146.9967),
    "Howland": (0.8067, 183.3833),          # 0 48.4 N, 176 37.0 W
    "Baker": (0.1950, 183.5217),
    "Gardner (Nikumaroro)": (-4.6750, 185.4830),
    "McKean": (-3.5950, 185.8750),
    "Nauru": (-0.5333, 166.9167),
    "Nukumanu": (-4.5000, 159.5000),
    "Tabiteuea (Gilberts)": (-1.35, 174.80),
}
# Position radioed at 0718 GMT: "4.33 SOUTH 159.7 EAST" (Chater report).
P0718_DM = (-(4 + 33/60), 159 + 7/60)    # read as degrees-minutes  (4 33 S, 159 07 E)
P0718_DEC = (-4.33, 159.7)               # read as decimal degrees
# USS Ontario's guard station, as usually quoted from her deck log (approximate).
ONTARIO = (-2.98, 165.38)

def ft_to_hpa(ft):
    """ICAO standard atmosphere: pressure altitude (ft) -> pressure (hPa)."""
    return 1013.25 * (1 - 6.87535e-6 * np.asarray(ft, float)) ** 5.2561

def gc_dist(lat1, lon1, lat2, lon2):
    """Great-circle distance in nautical miles."""
    p1, p2 = np.radians(lat1), np.radians(lat2); dl = np.radians(np.asarray(lon2) - lon1)
    a = np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2
    return 2 * R_NM * np.arcsin(np.sqrt(a))

def gc_bearing(lat1, lon1, lat2, lon2):
    """Initial true bearing (deg) from point 1 to point 2."""
    p1, p2 = np.radians(lat1), np.radians(lat2); dl = np.radians(np.asarray(lon2) - lon1)
    y = np.sin(dl) * np.cos(p2); x = np.cos(p1) * np.sin(p2) - np.sin(p1) * np.cos(p2) * np.cos(dl)
    return np.degrees(np.arctan2(y, x)) % 360

def gc_dest(lat, lon, brg, d_nm):
    """Destination given start, true bearing (deg) and distance (nm)."""
    p1, l1, b, a = np.radians(lat), np.radians(lon), np.radians(brg), np.asarray(d_nm) / R_NM
    p2 = np.arcsin(np.sin(p1) * np.cos(a) + np.cos(p1) * np.sin(a) * np.cos(b))
    l2 = l1 + np.arctan2(np.sin(b) * np.sin(a) * np.cos(p1), np.cos(a) - np.sin(p1) * np.sin(p2))
    return np.degrees(p2), np.degrees(l2) % 360

def gc_interp(p1, p2, f):
    """Point(s) at fraction f along the great circle p1 -> p2."""
    d = gc_dist(*p1, *p2); b = gc_bearing(*p1, *p2)
    return gc_dest(p1[0], p1[1], b, np.asarray(f) * d)

def wind_from(u, v):
    """Meteorological direction (deg the wind blows FROM) and speed."""
    return (np.degrees(np.arctan2(-u, -v)) % 360), np.hypot(u, v)

MS_TO_KT = 1.943844
