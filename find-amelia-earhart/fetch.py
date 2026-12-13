"""Optional primary-source downloads, checked against the scans used in this study."""
import argparse
import hashlib
from pathlib import Path
import subprocess

NARA = "https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/"
FILES = {
    "nav2": (NARA + "181_181-0282_92_A4-3EarhartSearchReport.pdf",
             "2919afd55327908abac0ebb9c954656dbbcfd6277f60f10414272f7fb71d17e6"),
    "rg21": (NARA + "181_181-0282_92_A4-3Earhart_2_part_1_of_4.pdf",
             "d1806bad90512fe12cba4db430a94098f6fb2c858ad66ff110cd81b959e96510"),
    "navy": (NARA + "038_A1-351_Box775_US-Navy-Report-of-the-Search-for-Amelia-Earhart.pdf",
             "f297ac0d280a454c1d4ebab03b8dd0f9a75634d2432ef2c7284ab09e5154be1c"),
    "deck": ("https://tighar.org/Projects/Earhart/Archives/Documents/Logs/Itascadecklog.pdf",
             "2bb3f26086c5dcfe3eb2f93e3972e336a667b9387b4d2b0ad921ad7d26cea7d6"),
    "maps": (NARA + "181_181-0282_M8-10_CommandantsEarhartSearchCharts_Folder1.pdf",
             "fc3361d5c3645d0152af261b2f33621ccf6bbeca45bfb885120b05c1c5eb35d1"),
    "more": (NARA + "181_181-0282_M8-10_CommandantsEarhartSearchCharts_Folder2.pdf",
             "56cc1c0f8549684d52dfc272fe5523842df482eb1715e45a769f5c54c5aefb48"),
}


def download(key, folder):
    url, digest = FILES[key]
    folder.mkdir(exist_ok=True, parents=True)
    path = folder / (key + ".pdf")
    src = path if path.exists() else path.with_suffix(".part")
    if src != path:
        subprocess.run(["curl", "--proto", "=https", "--proto-redir", "=https",
                        "--fail", "--location", "--max-time", "300", "-o", str(src), url], check=True)
    if hashlib.sha256(src.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Scan changed or incomplete at {src}, check before using")
    if src != path:
        src.replace(path)
    print("verified", path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("keys", nargs="*", help="choose from " + ", ".join(FILES))
    parser.add_argument("--folder", type=Path, default=Path("sources"))
    args = parser.parse_args()
    for key in args.keys or FILES:
        download(key, args.folder)
