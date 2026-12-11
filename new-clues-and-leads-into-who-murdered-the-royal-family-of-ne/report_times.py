"""Convert the times in Dinger's oral history and Nepali Times issue 47.

These are times assigned by the sources. The Operation Center log entry,
if one exists, has an unknown timestamp.
"""
from datetime import datetime
from zoneinfo import ZoneInfo

KATHMANDU = ZoneInfo("Asia/Kathmandu")
UTC = ZoneInfo("UTC")
WASHINGTON = ZoneInfo("America/New_York")
EVENTS = [
    ("2001-06-01T22:00", "approximate incoming call in Kathmandu (D2)"),
    ("2001-06-01T23:00", "Nepalnews report about one death (D8)"),
    ("2001-06-02T01:30", "Nepalnews update about additional deaths (D9)"),
    ("2001-06-02T02:30", "online attribution reported by this time (D10)"),
]


if __name__ == "__main__":
    print("Kathmandu         UTC               Washington        Event")
    for stamp, description in EVENTS:
        local = datetime.fromisoformat(stamp).replace(tzinfo=KATHMANDU)
        times = [local, local.astimezone(UTC), local.astimezone(WASHINGTON)]
        print("  ".join(t.strftime("%Y-%m-%d %H:%M") for t in times), description)
