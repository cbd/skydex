"""Work in the tangent plane of the field-census object, holding it out of all registrations."""

import csv
from hashlib import sha256
import io

import numpy as np

import archive
import photometry as p

ROOT = p.BASE
POS = (334.572660, 40.563863)
SINGLE = np.zeros((1, 2))


def prior():
    records = {}
    for tag, digest in (
        (
            "inspected",
            "2af2479b044ee2291555d0bff0412e5319deb0bee508ec6f75cfb1be01319126",
        ),
        (
            "lightcurves",
            "f2171561b7db0c0c195afd6ef39471463632257b82a80db6686c2e07434692d5",
        ),
    ):
        raw = (ROOT / ("field-" + tag + ".csv.raw")).read_bytes()
        assert sha256(raw).hexdigest() == digest, tag
        records[tag] = [
            q
            for q in csv.DictReader(io.StringIO(raw.decode("utf-8-sig")))
            if q["id"] == "10081"
        ]
    (obj,) = records["inspected"]
    assert (float(obj["ra"]), float(obj["dec"])) == POS
    return records


def optical():
    p.POINTS["B"] = POS
    archive.TRANSFERS.clear()
    for root in p.VISITS:
        archive.visit(root, "B", True)
    assert not archive.TRANSFERS
    frames = [p.Frame(v) for v in p.VISITS]
    first = frames[0]
    for f in frames:
        f.align(first)
        assert f.filter == "F814W" and f.registration[0] >= 7 and f.registration[2] >= 2
        assert f.registration[-2] < 50, (f.root, f.registration)
        assert min(p.norm(first.cat[f.standards[0]])) > 0.90
        assert abs(f.phot - 1) < 0.4 and f.factor > 0
    return frames


def field(f, xy):
    center = f.pixel(np.asarray(xy))
    edge = np.minimum(center, np.asarray(f.img.shape[::-1]) - 1 - center)
    margin = float(edge.min() * f.scale)
    entry = dict(
        visit=f.root,
        date=f.date,
        filter=f.filter,
        exposure=f.exposure,
        scale=f.scale,
        margin=margin,
        weight=f.weight,
        calibration=f.phot,
        registration=f.registration,
        sky=f.sky,
        scatter=f.sigma,
        detections=len(f.cat),
    )
    if margin > 0.75:
        z, dx, dy, good = f.patch(center, int(np.ceil(0.65 / f.scale)))
        entry.update(
            inner_missing=int((~good & (np.hypot(dx, dy) * f.scale < 0.28)).sum()),
            stars=len(p.psf_indices(f)),
        )
    return entry


def estimate(f, profile, xy, radius=0.22, order=1):
    coeff, rss, n, gain = p.fit_batch(
        f, profile, np.atleast_2d(xy), SINGLE, radius, order
    )
    return dict(
        amplitude=float(coeff[0, 0]),
        rss=float(rss[0]),
        pixels=int(n[0]),
        gain=float(gain[0]),
    )


def locator(frames, profiles, indices):
    pos = p.optimize(frames, profiles, SINGLE, indices)
    return dict(
        offset_mas=(np.array(pos[:2]) * 1000).round(4).tolist(),
        edge=bool(np.max(np.abs(pos[:2])) >= 0.0719),
        signal=float(pos[2]),
    )


def measure():
    prior()
    frames = optical()
    for f in frames:
        flag = field(f, [0.0, 0.0])
        assert flag["margin"] > 0.85 and flag["inner_missing"] == 0, flag
    profiles = [p.Profile(f) for f in frames]
    assert all(
        min(p.norm(f.cat[prof.ix])) > 1
        for f, prof in zip(frames, profiles, strict=True)
    )
    groups = dict(early=range(3), middle=[3], late=range(4, 8))
    positions = {k: locator(frames, profiles, v) for k, v in groups.items()}
    origin = np.array(positions["early"]["offset_mas"]) / 1000
    visits = []
    for i, (f, prof) in enumerate(zip(frames, profiles, strict=True)):
        details = field(f, origin)
        assert details["inner_missing"] == 0 and details["margin"] > 0.80
        changes = {}
        for r in [0.16, 0.22, 0.28]:
            for order in range(3):
                changes[f"{r:.2f}_{order}"] = estimate(f, prof, origin, r, order)[
                    "amplitude"
                ]
        near = np.argsort(p.norm(f.cat - origin))[:6]
        details.update(
            fixed=estimate(f, prof, origin),
            catalog=estimate(f, prof, [0.0, 0.0]),
            position=locator(frames, profiles, [i]),
            n_profile=len(prof.ix),
            aperture=float(f.aperture(origin)),
            census_aperture=float(f.aperture(np.zeros(2))),
            fits=changes,
            nearby=[
                [float(f.cat[k, 0]), float(f.cat[k, 1]), float(f.stars[k, 2])]
                for k in near
            ],
        )
        visits.append(details)
    epochs = {
        k: {
            label: float(np.mean([visits[j]["fits"][label] for j in indices]))
            for label in visits[0]["fits"]
        }
        for k, indices in groups.items()
    }
    return dict(positions=positions, epochs=epochs, visits=visits)
