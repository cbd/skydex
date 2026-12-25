"""Reproduce a two-exposure audit of late-list entry 34989, NGC 7250."""

import argparse
import csv
import io
import json
import os
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import numpy as np
from trail_input import Detector, ROOTS, HERE, PIN, catalogue, require
from trail_phot import (
    P,
    B,
    H,
    SUB,
    SHIFTS,
    GAIA,
    scale,
    offsets,
    grouped,
    search,
    photometry,
    profile,
)
from trail_plot import capture, render


def exposure(name, rows, logs):
    frame = Detector(name, logs)
    positions = offsets(rows)
    found = [[None] * len(SHIFTS) for _ in rows]
    record = frame.info
    record.update(coverage={}, references={})
    for chip in (2, 1):
        w = frame.coordinates(chip)
        sci = frame.plane(chip, False)
        dq = frame.plane(chip, True)
        record["coverage"][str(chip)] = search(w, chip, dq, positions, found)
        for label, where in (("P", P), ("B", B), ("H", H)):
            centre = w.all_world2pix([where], 0)[0]
            if not (
                np.minimum(centre, np.array(sci.shape[::-1]) - 1 - centre) >= 23
            ).all():
                continue
            q = photometry(w, sci, dq, where, shifts=(label == "P"))
            q["chip"] = chip
            require(label not in record["references"], "repeat reference in both chips")
            record["references"][label] = q
            if label == "P":
                require(chip == 2, "wrong chip for the listed peak")
                summary, trace = profile(w, sci, dq, record["mjd"], q)
                panels = capture(sci, dq, q, summary)
                record["column"] = summary
        del sci, dq
    require(
        "P" in record["references"] and "B" in record["references"], "missing reference"
    )
    return dict(name=name, report=record, found=found, trace=trace, panels=panels)


def csv_data(fields, rows):
    out = io.StringIO()
    w = csv.writer(out, lineterminator="\n")
    w.writerow(fields)
    w.writerows(rows)
    return out.getvalue().encode()


def table(rows, data):
    fields = [
        "selection",
        "id",
        "ra_deg",
        "dec_deg",
        "2013_nJy",
        "2015_nJy",
        "2023_nJy",
    ]
    fields += [
        n + "_" + s for n in ("ks", "kv") for s in ("chip", "centre_mas", "edge_mas")
    ]
    result = []
    for row, a, b in zip(rows, *data, strict=True):
        rec = [
            row[k] for k in ("selected", "id", "ra", "dec", "early", "oct2015", "late")
        ]
        for item in [a[0], b[0]]:
            if item is not None:
                rec.append(item[0])
                rec.extend(round(x, 4) if x <= 240 else ">240" for x in item[1:])
            else:
                rec.extend([""] * 3)
        result.append(rec)
    return csv_data(fields, result)


def export(rows, parts, with_image=True):
    require([p["name"] for p in parts] == list(ROOTS), "wrong order or missing product")
    records = {a["name"]: a["report"] for a in parts}
    found = [p["found"] for p in parts]
    checks = grouped(found, rows)
    (p,) = [r for r in rows if r["selected"] == "late" and r["id"] == "34989"]
    gaia = {
        name: float(np.linalg.norm((np.asarray(GAIA) - where) * scale(where[1])))
        for name, where in (("P", P), ("H", H))
    }
    product = dict(
        id=p,
        catalogue_sha256=PIN,
        gaia_dr3="1957256114785063936",
        gaia_arcsec=gaia,
        steps=SUB,
        views=records,
        screen=checks,
        directions=SHIFTS,
    )
    data = {
        "results.json": (
            json.dumps(product, indent=2, allow_nan=False, sort_keys=True) + "\n"
        ).encode(),
        "positions.csv": table(rows, found),
    }
    data["columns.csv"] = csv_data(
        ["exposure", "y_zero_based", "column_e", "DQ", "adjacent_16_e"],
        [[p["name"], *r] for p in parts for r in p["trace"]],
    )
    if with_image:
        data["columns.png"] = render(product, [p["panels"] for p in parts])
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--census", type=Path, help="saved, unmodified sources.csv")
    parser.add_argument("--out", type=Path, default=HERE / "recreated")
    args = parser.parse_args()
    rows = catalogue(args.census)
    logs = []
    parts = [exposure(name, rows, logs) for name in ROOTS]
    files = export(rows, parts)
    args.out.mkdir(exist_ok=True, parents=True)
    for name, b in files.items():
        (args.out / name).write_bytes(b)
    (args.out / "transfers.json").write_text(json.dumps(logs, indent=2) + "\n")
    print(f"Wrote {len(files)} products and the request log to {args.out}")


if __name__ == "__main__":
    main()
