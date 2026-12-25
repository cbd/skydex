"""Flag aperture overlaps from positions.csv using only the standard library."""

import argparse
import csv
import math
import sys


def distance(value):
    if value == ">240":
        return math.inf
    number = float(value)
    if not 0 <= number <= 240:
        raise ValueError(f"Invalid distance {value!r}")
    return number


def flags(source, radius=120, rule="edge"):
    if radius not in (80, 120, 160, 200) or rule not in ("centre", "edge"):
        raise ValueError("Choose one of the reported tests")
    seen = set()
    for row in csv.DictReader(source):
        key = row["selection"], row["id"]
        if key in seen or key[0] not in ("early", "late") or not key[1].isdigit():
            raise ValueError(f"Invalid or repeated catalogue key {key!r}")
        seen.add(key)
        pair = [row[f"{name}_{rule}_mas"] for name in ("ks", "kv")]
        if None in pair:
            raise ValueError(f"Incomplete record {key!r}")
        if "" in pair:
            flag = "no_coverage"
        else:
            a, b = (distance(v) <= radius for v in pair)
            flag = ("no_overlap", "ks_only", "kv_only", "both")[int(a) + 2 * int(b)]
        yield (*key, radius, rule, flag)
    if not seen:
        raise ValueError("No positions supplied")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--radius", type=int, choices=(80, 120, 160, 200), default=120)
    parser.add_argument("--rule", choices=("edge", "centre"), default="edge")
    args = parser.parse_args()
    rows = list(flags(sys.stdin, args.radius, args.rule))
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("selection", "id", "radius_mas", "rule", "flag"))
    writer.writerows(rows)


if __name__ == "__main__":
    main()
