"""Recalculate the local midpoint test in Table A1, using only Python 3."""
from collections import defaultdict
import csv
from pathlib import Path
from statistics import median


def read_times(path):
    times = {}
    with path.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            key = (int(row["sector"]), int(row["cycle"]), row["eclipse"])
            if key in times or key[2] not in ("primary", "secondary"):
                raise ValueError(f"Check entry {key}")
            times[key] = float(row["btjd_tdb"])
    return times


def offsets(times):
    # Never join across sectors, even if the cycle numbers coincide.
    by_sector = defaultdict(list)
    for (sector, cycle, kind), middle in sorted(times.items()):
        if kind != "secondary":
            continue
        left = times.get((sector, cycle, "primary"))
        right = times.get((sector, cycle + 1, "primary"))
        if left is None or right is None:
            continue
        if not left < middle < right:
            raise ValueError(f"Check eclipse order at {sector}, {cycle}")
        by_sector[sector].append(1440 * (middle - (left + right) / 2))
    return by_sector


if __name__ == "__main__":
    times = read_times(Path(__file__).with_name("tess-minima.csv"))
    groups = offsets(times)
    counts = {s: len(vals) for s, vals in groups.items()}
    if len(times) != 61 or counts != {18: 6, 58: 8, 85: 6, 86: 2}:
        raise ValueError("The numbers of events or complete triplets differ from Table A1")
    print("Sector    Triplets    Median offset (min)")
    for s, vals in sorted(groups.items()):
        print(f"{s:6}    {len(vals):8}    {median(vals):+8.2f}")
    change = median(groups[86]) - median(groups[18])
    print(f"Change from sector 18 to 86: {change:+.1f} min")
    if round(change, 1) != -79.1:
        raise ValueError("The change differs from the published comparison")
