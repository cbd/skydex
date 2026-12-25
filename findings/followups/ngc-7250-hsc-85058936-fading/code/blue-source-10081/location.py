"""Localize the compact residuals and compare them to other field positions."""

import datetime
import numpy as np
import photometry as p
import scene
import contrast
from contrast import ORIGIN

Y, X = np.mgrid[-16:17, -16:17] * 0.005
OFFSETS = np.column_stack([X.ravel(), Y.ravel()])
ZERO = len(OFFSETS) // 2


def likelihood(f, profile, centers):
    delta, z, valid, _ = p.geometry(f, centers, 0.22)
    model = p.design(f, profile, delta, scene.SINGLE, 1)
    plane = model[:, :, 1:] * valid[:, :, None]
    proj = np.linalg.pinv(plane)
    data = z * valid
    background = plane @ (proj @ data[:, :, None])
    cleaned = data - background[:, :, 0]
    profile_grid = (
        profile(delta[:, None, :, :] - (OFFSETS @ f.trans[:2])[None, :, None, :])
        * valid[:, None, :]
    )
    coeff = proj @ np.swapaxes(profile_grid, 1, 2)
    reduced = profile_grid - np.swapaxes(plane @ coeff, 1, 2)
    cross = (reduced * cleaned[:, None, :]).sum(axis=2)
    power = (reduced**2).sum(axis=2)
    fitted = cross / power
    score = np.maximum(cross, 0.0) ** 2 / power / (f.sigma * f.phot) ** 2
    return score, fitted


def read(scores, signals):
    grid = np.sum(scores, axis=0)
    peak = grid.argmax(axis=1)
    signal = np.mean(signals, axis=0)
    fixed = signal[:, ZERO]
    best = signal[np.arange(len(peak)), peak]
    xy = OFFSETS[peak] * 1000
    boundary = (np.abs(xy).max(axis=1) >= 80) | (grid.max(axis=1) <= 0)
    return np.column_stack(
        [xy, fixed, best, boundary.astype(float), grid[:, ZERO], grid.max(axis=1)]
    )


def scan(frames, models, centers, epoch):
    selected = {"first": [0, 1, 2], "middle": [3], "late": [4, 5, 6, 7]}[epoch]
    sets = {"all": slice(None)}
    if epoch == "late":
        sets.update(left=slice(0, 2), right=slice(2, 4))
    answers = {k: [] for k in sets}
    for i in range(0, len(centers), 5):
        block = centers[i : i + 5]
        values = [likelihood(frames[k], models[k], block) for k in selected]
        scores, fits = zip(*values, strict=True)
        for label, g in sets.items():
            answers[label].append(read(scores[g], fits[g]))
    return {label: np.vstack(blocks) for label, blocks in answers.items()}


def matched(frames):
    first = frames[0]
    coords = first.cat[(first.stars[:, 2] > 250) & (first.stars[:, 2] < 1800)]
    coords = contrast.v.valid_centers(frames, coords)
    # Obvious stars measure repeatability. Requiring a detection on every
    # date means that they cannot provide a motion limit for the faint source.
    good = np.ones(len(coords), bool)
    for f in frames:
        sep = p.norm(coords[:, None, :] - f.cat[None, :, :])
        j = sep.argmin(1)
        good &= (sep.min(axis=1) < 0.085) & (sep.argmin(0)[j] == np.arange(len(coords)))
    return coords[good]


def displaced(frames):
    f = frames[4]
    first = frames[0]
    late = f.cat[(p.norm(f.cat - ORIGIN) < 4) & (f.stars[:, 2] > 260)]
    passed = np.ones(len(late), bool)
    for frame in frames[5:]:
        sep = p.norm(late[:, None, :] - frame.cat[None, :, :])
        passed &= sep.min(axis=1) < 0.075
    common = late[passed]
    near = p.norm(first.cat[None, :, :] - common[:, None, :]).min(axis=1)
    flux = np.array([[f.aperture(q) for f in frames] for q in common], float)
    nonempty = np.isfinite(flux).all(axis=1)
    rows = []
    for q, v, r in zip(common[nonempty], flux[nonempty], near[nonempty], strict=True):
        early = float(np.mean(v[:3]))
        late = float(np.mean(v[4:]))
        rows.append(
            dict(
                offset=(q - ORIGIN).tolist(),
                early=early,
                late=late,
                nearest_early=float(r),
                increase=late - early,
            )
        )
    return dict(
        in_circle=len(passed),
        consistent=int(passed.sum()),
        valid=len(rows),
        unmatched=sum(r["nearest_early"] > 0.1 for r in rows),
        above_500=sum(r["increase"] >= 500 for r in rows),
        ordered=sorted(rows, key=lambda r: -r["increase"]),
    )


def drift(frames):
    dates = [datetime.date.fromisoformat(f.date) for f in frames]
    days = np.array([(t - dates[0]).days for t in dates], dtype=float)
    mid = float(days[3] - days[:3].mean())
    late = float(days[4:].mean() - days[:3].mean())
    return late / mid


def motion():
    frames, models = contrast.suite()
    pts = matched(frames)
    assert len(pts) >= 8, len(pts)
    rate = drift(frames)
    places = np.vstack([ORIGIN, pts])
    outputs = {
        k: scan(frames, models, places, k)["all"] for k in ["first", "middle", "late"]
    }
    valid = np.all([val[:, 4] == 0 for val in outputs.values()], axis=0)
    first, middle, late = [outputs[k][:, :2] for k in ("first", "middle", "late")]
    speed = middle - first
    forecast = first + rate * speed
    info = dict(
        valid=int(valid.sum()) - int(valid[0]),
        candidate_valid=bool(valid[0]),
        scale=float(rate),
        predicted=forecast[0].tolist(),
        controls=len(pts),
        search=displaced(frames),
    )
    for tag, row in [
        ("middle", speed),
        ("late", late - first),
        ("forecast", late - forecast),
    ]:
        dist = p.norm(row)
        control = dist[1:][valid[1:]]
        info[tag] = dict(
            offset=row[0].tolist(),
            length=float(dist[0]),
            med=float(np.median(control)),
            p90=float(np.percentile(control, 90)),
            ge=int(np.sum(control >= dist[0])),
        )
    return info, dict(xy=places, **outputs)


def coincidence():
    frames, models = contrast.suite()
    xy, _, selected = contrast.sample()
    picks = np.union1d(selected["sky"], selected["sky_ap"])
    idx = np.r_[0, picks]
    readings = scan(frames, models, xy[idx], "late")
    result = {}
    for key, tab in readings.items():
        real = tab[0].tolist()
        out = dict(target=real, sets={})
        for tag in ["sky", "sky_ap"]:
            use = np.isin(idx, selected[tag])
            assert use.sum() == 200
            d = p.norm(tab[:, :2])
            good = tab[:, 4] == 0
            near = (d <= 20) & good
            bright = tab[:, 2] >= real[2]
            out["sets"][tag] = dict(
                n=int(use.sum()),
                high=int((bright & use).sum()),
                boundary=int((~good & use).sum()),
                close=int((use & near).sum()),
                both=int((use & near & bright).sum()),
            )
        result[key] = out
    return result, dict(xy=xy[idx], grid_indices=idx, **readings)
