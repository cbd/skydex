"""Compare the two visible-light exposures with their shared mosaic."""

import numpy as np
import colors
import exposures as e
import photometry as p
import singles

NAMES = ("icuq03ktq", "icuq03kxq")


def native_aperture(f, chi):
    center = singles.ORIGIN
    pix = f.pixel(center)
    m = int(np.ceil(0.6 / f.scale))
    z, dx, dy, good = f.patch(pix, m)
    r = np.hypot(dx, dy) * f.scale
    area = p.disk(dx, dy, 0.12 / f.scale)
    missing = (area > 0) & ~good
    ring = z[(r >= 0.35) & (r <= 0.60) & good]
    for _ in range(3):
        mid = np.median(ring)
        ring = ring[np.abs(ring - mid) < 3 * max(p.robust(ring), f.sigma)]
    assert len(ring) > 50
    flux = float((area * good * (z - np.median(ring))).sum())
    return dict(
        good_pixels=int(((area > 0) & good).sum()),
        lost_pixels=int(missing.sum()),
        lost_fraction=float(area[missing].sum() / area.sum()),
        sky_pixels=len(ring),
        partial=float(flux * chi),
        full=float(flux * chi) if not missing.any() else None,
    )


def measure():
    red, *frames = colors.stage((colors.I[0], *colors.V))
    gains, _, _ = colors.calibration(frames)
    assert [r.root for r in frames] == list(colors.V)
    for f, g in zip(frames, gains["gains"], strict=True):
        f.phot = g
    mosaic = frames[-1]
    ref = red.cat[(p.norm(red.cat) > 1) & (p.norm(red.cat) < 13)]
    cal = singles.sources(mosaic)
    chips = {name: e.Chip(name, ref) for name in NAMES}
    by_name = {key: singles.measure(chips, key, cal) for key in NAMES}
    summary = singles.calibrate(list(by_name.values()))
    for name, r in by_name.items():
        f = chips[name]
        r["aperture"] = native_aperture(f, r["gain"])
        model, _ = singles.profiles(chips, name)
        variants = {}
        for rad in (0.16, 0.22, 0.28):
            for degree in range(3):
                a, q, _, _ = singles.amplitudes(
                    f, model, singles.ORIGIN[None, :], rad, degree
                )
                variants[f"{rad:.2f}_{degree}"] = dict(
                    clean=bool(q[0]), amp=float(r["gain"] * a[0])
                )
        assert abs(variants["0.22_1"]["amp"] - r["calibrated"]) < 0.00001
        r["variants"] = variants
    reference = colors.scene.estimate(mosaic, p.Profile(mosaic), singles.ORIGIN)
    return dict(
        mosaic=reference,
        calibration=gains,
        stars=len(cal),
        summary=summary,
        frames=by_name,
    )
