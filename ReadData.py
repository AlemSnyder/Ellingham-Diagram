#! ./.venv/bin/python

# Scrape Shomate coefficients from https://webbook.nist.gov/cgi/cbook.cgi then
# save them to the data folder as one JSON file per species and phase.
#
# https://webbook.nist.gov/cgi/cbook.cgi?ID=C1345251 is FeO
#
# Usage:
#   ./ReadData.py                    # download METALS (solid, liquid) and GASES (gas)
#   ./ReadData.py 1345-25-1=FeO      # specific CAS=label pairs (solid, liquid)
#   ./ReadData.py --gas 7782-44-7=O2 # specific CAS=label pairs (gas)
#   ./ReadData.py --force            # re-download even if cached
#
# Shomate equations (t = T / 1000, T in K):
#   Cp          = A + B*t + C*t^2 + D*t^3 + E/t^2                  [J/mol/K]
#   H - H298.15 = A*t + B*t^2/2 + C*t^3/3 + D*t^4/4 - E/t + F - H  [kJ/mol]
#   S           = A*ln(t) + B*t + C*t^2/2 + D*t^3/3 - E/(2*t^2) + G [J/mol/K]

import json
import re
import sys
import time
from pathlib import Path

import requests
from bs4 import BeautifulSoup

URL = "https://webbook.nist.gov/cgi/cbook.cgi"
DATA_DIR = Path(__file__).resolve().parent / "data"
HEADERS = {"User-Agent": "Ellingham-Diagram scraper (academic use)"}
REQUEST_DELAY = 1.0  # seconds between requests

# NIST page types: JANAFS = solid, JANAFL = liquid, JANAFG = gas
PAGE_TYPES = {"solid": "JANAFS", "liquid": "JANAFL", "gas": "JANAFG"}
CONDENSED_PHASES = ("solid", "liquid")  # metals and their oxides
GAS_PHASES = ("gas",)  # reactant gasses such as O2
COEFFICIENTS = ("A", "B", "C", "D", "E", "F", "G", "H")

# https://webbook.nist.gov/cgi/cbook.cgi?Formula=FeO&NoIon=on&Units=SI

# CAS number (with dashes) -> label. Extend as needed.
# Metals and their oxides: only solid and liquid data is downloaded.
METALS = {
    "7439-89-6": "Fe",
    "1345-25-1": "FeO",
}

# Gasses: only gas phase data is downloaded.
GASES = {
    "7782-44-7": "O2",
}


def cas_to_id(cas: str) -> str:
    """1345-25-1 -> C1345251"""
    return "C" + cas.replace("-", "")


def parse_number(text: str) -> float:
    """Parse '-4.501232×10-10' (exponent from a <sup>) or '68.19920'."""
    text = text.replace("\u2212", "-").strip()
    match = re.fullmatch(r"([-+]?[\d.]+)\s*[×x]\s*10\s*([-+]?\d+)", text)
    if match:
        return float(match.group(1)) * 10 ** int(match.group(2))
    return float(text)


def fetch_page(cas: str, page_type: str) -> str:
    params = {"ID": cas_to_id(cas), "Units": "SI", "Type": page_type, "Table": "on"}
    response = requests.get(URL, params=params, headers=HEADERS, timeout=30)
    response.raise_for_status()
    return response.text


def parse_shomate(html: str) -> dict:
    """Return {'name', 'formula', 'ranges': [{'T_min', 'T_max', 'A'..'H', ...}]}."""
    soup = BeautifulSoup(html, "lxml")

    title = soup.find("h1", id="Top")
    name = title.get_text(strip=True) if title else None

    formula = None
    for strong in soup.find_all("strong"):
        if strong.get_text(strip=True).startswith("Formula"):
            formula = strong.parent.get_text(" ", strip=True).split(":", 1)[-1].strip()
            break

    ranges = []
    for table in soup.find_all("table", class_="data"):
        # Each row is a label plus one cell per temperature range.
        rows = {}
        for tr in table.find_all("tr"):
            th, cells = tr.find("th"), tr.find_all("td")
            if th and cells:
                rows[th.get_text(strip=True)] = [c.get_text("", strip=True) for c in cells]
        if "Temperature (K)" not in rows or "A" not in rows:
            continue  # not a coefficient table

        for i, t_range in enumerate(rows["Temperature (K)"]):
            t_min, t_max = (float(x) for x in t_range.split("to"))
            entry = {"T_min": t_min, "T_max": t_max}
            for key in COEFFICIENTS:
                entry[key] = parse_number(rows[key][i])
            entry["reference"] = rows["Reference"][i] if "Reference" in rows else None
            entry["comment"] = rows["Comment"][i] if "Comment" in rows else None
            ranges.append(entry)

    return {"name": name, "formula": formula, "ranges": ranges}


def download_species(
    cas: str, label: str, phases: tuple[str, ...], force: bool = False
) -> list[Path]:
    """Download Shomate coefficients for the given phases. Returns the files."""
    DATA_DIR.mkdir(exist_ok=True)
    saved = []
    for phase in phases:
        page_type = PAGE_TYPES[phase]
        path = DATA_DIR / f"{label}_{cas}_{phase}.json"
        if path.exists() and not force:
            saved.append(path)
            continue

        time.sleep(REQUEST_DELAY)
        parsed = parse_shomate(fetch_page(cas, page_type))
        if not parsed["ranges"]:
            continue  # no Shomate data for this phase

        record = {
            "cas": cas,
            "label": label,
            "phase": phase,
            "source": f"{URL}?ID={cas_to_id(cas)}&Units=SI&Type={page_type}&Table=on",
            **parsed,
        }
        path.write_text(json.dumps(record, indent=2, ensure_ascii=False))
        saved.append(path)
    return saved


def main(argv: list[str]) -> None:
    force = "--force" in argv
    gas = "--gas" in argv
    pairs = [a for a in argv if a.startswith("CAS=")]

    # Optional CAS=label arguments replace the default lists; --gas marks them as gasses.
    if pairs:
        custom = dict(p.split("=", 1) for p in pairs)
        jobs = [(custom, GAS_PHASES if gas else CONDENSED_PHASES)]
    else:
        jobs = [(METALS, CONDENSED_PHASES), (GASES, GAS_PHASES)]

    for species, phases in jobs:
        for cas, label in species.items():
            files = download_species(cas, label, phases, force=force)
            print(f"{label} ({cas}): {', '.join(p.name for p in files) or 'no Shomate data'}")


if __name__ == "__main__":
    main(sys.argv[1:])
