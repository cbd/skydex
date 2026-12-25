"""Reproduce the 10081 follow-up from the public pinned inputs."""

import argparse
import json
import os
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import numpy as np
import archive
import bands
import cadence
import colors
import contrast
import figure
import location
import photometry as p
import portrait
import scene
import singles
import tables
import vnative

STAGES = ("red", "detectors", "colors", "visible", "infrared", "cadence")


def calculate(stage):
    results = {}
    samples = {}

    def add(key, pair):
        summary, raw = pair
        results[key] = summary
        samples[key] = raw if isinstance(raw, dict) else {"samples": raw}

    if stage == "red":
        results["optical"] = scene.measure()
        results["balance"] = contrast.diagnostics()
        add("controls", contrast.controls())
        add("one", contrast.trial(1))
        add("two", contrast.trial(2))
        add("motion", location.motion())
        add("coincidence", location.coincidence())
        add("stamps", portrait.make())
    elif stage == "detectors":
        results[stage] = singles.run("fit", p.BASE)
    elif stage == "colors":
        add("color", colors.optical_table())
        add("filters", colors.controls())
        for group in (1, 2):
            add("vt" + str(group), colors.injection(group))
    elif stage == "visible":
        results[stage] = vnative.measure()
    elif stage == "infrared":
        add("webbgeom", bands.geometry())
        add("webb", bands.measure())
        for group in (1, 2):
            add("wt" + str(group), bands.control(group))
    elif stage == "cadence":
        add("cadence", cadence.measure(p.BASE))
    else:
        raise ValueError(stage)
    return results, samples


def reproduce(stage, dest, offline):
    archive.TRANSFERS.clear()
    archive.acquire(stage, offline)
    downloaded = sum(v[2] for v in archive.TRANSFERS)
    reads = len(archive.TRANSFERS)
    assert not offline or not reads
    results, samples = calculate(stage)
    dest.mkdir(exist_ok=True, parents=True)
    (dest / (stage + ".json")).write_text(
        json.dumps(results, allow_nan=False, sort_keys=True, separators=(",", ":"))
        + "\n"
    )
    if stage == "red":
        image = figure.create(
            results["balance"]["epochs"],
            results["optical"]["epochs"],
            results["stamps"],
            samples["stamps"]["panels"].tolist(),
        )
        (dest / "blue.png").write_bytes(image)
    tables.output(dest, stage, results, samples)
    for name, arrays in samples.items():
        np.savez_compressed(dest / (name + ".npz"), **arrays)
    print(stage, "complete,", reads, "reads,", downloaded, "bytes fetched")
    return results, samples


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--offline", action="store_true", help="require every input in SKYDEX_DATA"
    )
    parser.add_argument(
        "--stage",
        choices=STAGES,
        action="append",
        help="repeat to select several stages",
    )
    parser.add_argument("--output", type=Path, default=Path("ngc7250-10081-results"))
    args = parser.parse_args()
    for stage in args.stage or STAGES:
        reproduce(stage, args.output, args.offline)


if __name__ == "__main__":
    main()
