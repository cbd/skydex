"""Rebuild the NGC 7250 star B follow-up from pinned public data."""

import argparse
import json
import math
import os
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import numpy as np
from astropy.io import fits
import archive
import exposures
import independent
import selection
import photometry as phot
import validation as val


def save(path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, allow_nan=False, indent=2) + "\n")


def credits():
    out = {}
    for root in phot.VISITS + phot.WEBB:
        with (phot.BASE / "headers" / ("head-" + root + ".raw")).open("rb") as fh:
            h = fits.Header.fromfile(fh)
        keys = (
            "TELESCOP",
            "INSTRUME",
            "DETECTOR",
            "PROPOSID",
            "PROGRAM",
            "PI_NAME",
            "PR_INV_L",
            "PR_INV_F",
            "TARGNAME",
            "DATE-OBS",
            "EXPSTART",
        )
        out[root] = {k: h[k] for k in keys if k in h}
    return out


def image_data(table):
    model = phot.Matched(phot.load())
    stamps = model.stamps([[0.0, 0.0]])
    maps = model.subtract(stamps)
    panels = [stamps[g].mean(axis=0)[0] for g in model.groups[:3]]
    panels.extend([maps[0][0], maps[2][0], phot.observed(phot.webb(), [[0.0, 0.0]])[0]])
    return {
        "panels": phot.rounded(panels, 4),
        "step": phot.STEP,
        "table": table,
        "peaks_mas": phot.rounded(val.displacements(stamps, model)[0] * 1000, 2),
    }


def summarize(table, calibration, sweep, splits):
    flux = np.array([row["fitted"] for row in table["rows"]]).T
    delta = val.changes(flux)
    # Keep the larger of two split-profile null SDs. Combining in quadrature
    # with the bootstrap term is a scale diagnostic, not a Gaussian p-value.
    nulls = [s["injection"]["results"]["no_return"] for s in splits]
    bias = max(s["pcts"][2][1] for s in nulls)
    sd = max(s["sd"][1] for s in nulls)
    combined = math.hypot(sd, calibration["scale_err"][1])
    variants = [s[-3] for s in sweep if s[0] == "webb" and s[1] == 0]
    assert len(variants) == 9
    return dict(
        epoch_nJy=phot.rounded(
            np.column_stack([flux[:, :3].mean(axis=1), flux[:, 3], flux[:, 4:].mean(axis=1)]), 3
        ),
        changes_nJy=phot.rounded(delta, 3),
        sigma_scale=round(combined, 3),
        largest_null_median=bias,
        relative_to_null=round(float((delta[0, 1] - bias) / combined), 3),
        sky_radius_range=[min(variants), max(variants)],
    )


def baseline():
    return dict(
        visits=val.measurements_table(),
        archives=credits(),
        calibration=val.diagnose(),
        positions=val.checks(),
        native_scan=phot.measurements()["scan"],
    )


def trial(group):
    return dict(injection=val.simulate(group=group), position=val.measure(group=group))


def collect(core, sweep, splits):
    return dict(
        summary=summarize(core["visits"], core["calibration"], sweep, splits),
        **core,
        profile_splits=splits,
        sensitivity=sweep,
    )


def primary():
    return collect(baseline(), val.sensitivity(), [trial(group) for group in (1, 2)])


def execute(stage, out, offline=False):
    out.mkdir(parents=True, exist_ok=True)
    if stage in ("all", "primary"):
        archive.acquire("primary", offline)
        result = primary()
        save(out / "primary.json", result)
        save(out / "figure-input.json", image_data(result["visits"]))
        save(out / "references.json", exposures.reference_catalog())
        if stage == "primary":
            return result
    if stage in ("all", "control"):
        archive.acquire("control", offline)
        control = val.positive()
        save(out / "control.json", control)
        if stage == "control":
            return control
    if stage in ("all", "detector"):
        archive.acquire("detector", offline)
        ref = json.loads((out / "references.json").read_text())
        detector = exposures.report(ref)
        save(out / "detector.json", detector)
        if stage == "detector":
            return detector
    if stage in ("all", "stress"):
        archive.acquire("primary", offline)
        for root in independent.LOW:
            archive.chip(root, phot.VISITS[3], offline)
        stress = dict(reference=independent.split_reference(), masks=independent.sky_checks())
        save(out / "stress.json", stress)
        if stage == "stress":
            return stress
    if stage in ("all", "selection"):
        archive.acquire("primary", offline)
        extra = [selection.measurements(group) for group in (1, 2)]
        save(out / "selection.json", extra)
        if stage == "selection":
            return extra
    if stage in ("figure", "all"):
        from figure import render

        render(json.loads((out / "figure-input.json").read_text()), out / "star-b.png")
        if stage == "figure":
            return
    if stage in ("combine", "all"):
        values = {
            k: json.loads((out / (k + ".json")).read_text())
            for k in ("primary", "control", "detector", "stress")
        }
        save(out / "results.json", values)
        return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offline", action="store_true", help="refuse any missing inputs")
    parser.add_argument(
        "--stage",
        choices=[
            "all",
            "primary",
            "detector",
            "control",
            "stress",
            "selection",
            "figure",
            "combine",
        ],
        default="all",
    )
    parser.add_argument("--results", type=Path, default=Path("ngc7250-results"))
    args = parser.parse_args()
    execute(args.stage, args.results, args.offline)
    print(f"Wrote {args.stage} results under {args.results}")


if __name__ == "__main__":
    main()
