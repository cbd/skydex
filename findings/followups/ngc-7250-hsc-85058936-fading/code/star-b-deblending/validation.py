"""Field controls, independent profile splits, injections and location tests."""

from functools import lru_cache
import numpy as np
from photometry import (
    XY,
    X,
    Y,
    R,
    RING,
    STEP,
    Matched,
    design,
    fit_batch,
    geometry,
    interp,
    load,
    norm,
    observed,
    prepare,
    robust,
    rounded,
    scene_for,
    webb,
)

SEED = 7250


def valid_centers(frames, positions):
    keep = norm(positions) > 0.8
    for f in frames:
        pix = f.pixel(positions)
        edge = np.min(np.minimum(pix, np.array(f.img.shape[::-1]) - 1 - pix), axis=1) * f.scale
        keep &= edge > 1.05
        k = np.flatnonzero(keep)
        _, _, good, weight = geometry(f, positions[k], 0.26)
        delta = f.pixel(positions[k])
        n = int(np.ceil(0.26 / f.scale)) + 1
        yy, xx = np.mgrid[-n : n + 1, -n : n + 1]
        pixoff = np.stack((xx.ravel(), yy.ravel()), axis=-1)
        dist = norm(np.rint(delta)[:, None, :] + pixoff - delta[:, None, :]) * f.scale
        keep[k] &= np.all((dist > 0.22) | ((weight > 0.4) & good), axis=1)
        keep[k] &= np.nanmedian(np.where(dist < 0.14, weight, np.nan), axis=1) > 0.65
    return positions[keep]


def environment(f, centers):
    d, z, good, _ = geometry(f, centers, 0.42)
    r = norm(d) * f.scale
    ann = np.where((r >= 0.24) & good, z, np.nan)
    sky = np.nanmedian(ann, axis=1)
    rms = robust(ann, axis=1)
    aperture = np.sum(np.where((r < 0.12) & good, z - sky[:, None], 0.0), axis=1)
    return np.column_stack([sky, rms, aperture])


@lru_cache(maxsize=1)
def controls():
    frames, _ = prepare()
    y, x = np.mgrid[-32:16, -22:22] * 0.55
    grid = np.column_stack([x.ravel() + 0.171, y.ravel() - 0.113])
    pos = valid_centers(frames, grid)
    env = environment(frames[3], pos)
    target = environment(frames[3], [[0, 0]])[0]
    distance = ((env[:, 0] - target[0]) / max(5.0, abs(target[0]) * 0.3)) ** 2
    distance += (np.log(np.maximum(env[:, 1], 0.01) / target[1]) / np.log(1.5)) ** 2
    distance += ((env[:, 2] - target[2]) / 100.0) ** 2
    order = np.argsort(distance)
    bright = frames[0].stars[:, 2]
    stars = valid_centers(frames, frames[0].cat[(bright >= 200) & (bright <= 600)])
    return pos[order], env[order], target, stars


def changes(x):
    a = x[:, :3].mean(axis=1) - x[:, 3]
    b = x[:, 4:].mean(axis=1) - x[:, 3]
    c = x[:, 4:6].mean(axis=1) - x[:, 3]
    d = x[:, 6:].mean(axis=1) - x[:, 3]
    return np.column_stack([a, b, c, d])


def summary(a, obs):
    q = np.percentile(a, [2.5, 16, 50, 84, 97.5], axis=0)
    return dict(
        n=len(a),
        pcts=rounded(q, 2),
        mad_sigma=rounded(robust(a, axis=0), 2),
        sd=rounded(a.std(axis=0, ddof=1), 2),
        exceed=(a >= obs).sum(axis=0).tolist(),
        joint=int(((a[:, 0] >= obs[0]) & (a[:, 1] >= obs[1])).sum()),
        shared_r=round(float(np.corrcoef(a[:, :2].T)[0, 1]), 3),
    )


def forced(centers, label="webb", group=0, radius=0.22, order=1):
    frames, ps = prepare(group)
    scene = scene_for(label)
    return np.column_stack(
        [fit_batch(f, p, centers, scene, radius, order)[0][:, 0] for f, p in zip(frames, ps)]
    )


def simulate(
    label="webb",
    group=1,
    late=120.0,
    repeats=2,
    radius=0.22,
    order=1,
    raw=False,
    calibrated=True,
    common_mas=6.0,
    differential_mas=3.0,
    companions=(100.0, 125.0),
):
    # A and B are disjoint sets of stars sorted by brightness and alternated.
    # Inject analytic copies of the held-out empirical PSF into actual pixel patches.
    frames, train = prepare(group)
    _, truth = prepare(3 - group)
    pos, _, _, _ = controls()
    centers = np.tile(pos[:200], (repeats, 1))
    scene = scene_for(label)
    geometry_in = scene_for("webb")
    gain = reference(label, group, radius, order)[2] if calibrated else np.ones(8)
    modelnames = ["no_return", "return", "south", "east", "constant"]
    scenarios = np.zeros((len(modelnames), len(centers), 8))
    rng = np.random.default_rng(SEED + group)
    common = rng.normal(0, common_mas / 1000, (len(centers), 2))
    rel = rng.normal(0, differential_mas / 1000, (len(centers), 3, 2))
    rng_constant = np.random.default_rng(SEED + group + 420)
    for k, (f, p, other) in enumerate(zip(frames, train, truth)):
        assert not np.intersect1d(p.ix, other.ix).size
        d, z, ok, _ = geometry(f, centers, radius)
        a = design(f, p, d, scene, order)
        op = np.linalg.pinv(a * ok[:, :, None])[:, 0, :]
        jitter = rng.normal(size=(len(centers), 2)) * (0.004 if k < 4 else 0.006)
        actual = geometry_in[None, :, :] + (common + jitter)[:, None, :] + rel
        delta = actual @ f.trans[:2]
        templates = np.stack(
            [np.maximum(0, other(d - delta[:, j, None, :])) for j in range(3)], axis=-1
        )
        unit = f.phot * f.factor / f.exposure
        baseline = np.array([270.0 if k < 3 else 0.0, *companions])
        signal = rng.poisson((templates @ baseline) / unit) * unit
        base = ((z + signal) * op).sum(axis=1)
        scenarios[:, :, k] = base
        if k >= 3:
            extra = rng_constant.poisson(templates[:, :, 0] * 270.0 / unit) * unit
            scenarios[4, :, k] += np.sum(extra * op, axis=1)
        if k >= 4:
            for j in range(3):
                extra = rng.poisson(templates[:, :, j] * late / unit) * unit
                scenarios[j + 1, :, k] += np.sum(extra * op, axis=1)
    scenarios *= gain
    obs = changes(forced([[0, 0]], label, group, radius, order) * gain)[0]
    results = {}
    for j, key in enumerate(modelnames):
        stats = changes(scenarios[j])
        if raw:
            results[key] = rounded(stats, 4)
            continue
        stats_out = summary(stats, obs)
        stats_out["pass3"] = int(
            np.sum(
                stats[:, 1]
                > 3 * robust(changes(scenarios[0])[:, 1]) + np.median(changes(scenarios[0])[:, 1])
            )
        )
        stats_out["fraction"] = rounded(
            np.percentile(stats[:, 1] / stats[:, 0], [2.5, 16, 50, 84, 97.5]), 3
        )
        results[key] = stats_out
    return dict(
        n_fields=min(200, len(pos)),
        group=group,
        obs=rounded(obs, 2),
        late=late,
        calibrated=calibrated,
        results=results,
    )


@lru_cache(maxsize=1)
def candidates():
    frames, _ = prepare()
    f = frames[0]
    a = f.stars
    d = norm(f.cat[:, None] - f.cat[None, :])
    np.fill_diagonal(d, np.inf)
    nearby = np.max(np.where(d < 0.28, a[None, :, 2], 0), axis=1) / a[:, 2]
    use = (
        (a[:, 2] > 300) & (a[:, 2] < 5000) & (a[:, 3] > 0.09) & (a[:, 3] < 0.42) & (nearby < 0.28)
    )
    pts = valid_centers(frames, f.cat[use])
    order = np.argsort(pts[:, 0])
    return pts[order]


@lru_cache(maxsize=32)
def reference(label="webb", group=0, radius=0.22, order=1):
    pts = candidates()
    vectors = forced(pts, label, group, radius, order)
    # Selection uses the first image only. Even and odd rows interleave in sky position.
    cal = vectors[::2]
    base = np.mean(cal[:, :3], axis=1)
    ratio = cal / base[:, None]
    gain = 1.0 / np.median(ratio, axis=0)
    return pts, vectors, gain


def diagnose(label="webb", group=0, radius=0.22, order=1):
    frames, profiles = prepare(group)
    pts, vectors, gain = reference(label, group, radius, order)
    test = vectors[1::2]
    ratio = test / test[:, :3].mean(axis=1)[:, None]
    obs = forced([[0, 0]], label, group, radius, order)
    ap = np.array([[f.aperture(p) for f in frames] for p in pts])
    gain_ap = np.nanmedian(ap / ap[:, :3].mean(axis=1)[:, None], axis=0)
    rng = np.random.default_rng(7625)
    cal = vectors[::2]
    boot = cal[rng.integers(0, len(cal), (1000, len(cal)))]
    bootgain = 1.0 / np.median(boot / boot[:, :, :3].mean(axis=2)[:, :, None], axis=1)
    z = changes(obs * gain)[0]
    grid, _, _, stars = controls()
    data = dict(
        n=len(pts),
        cal=len(cal),
        held=len(test),
        gain=rounded(gain, 4),
        gain_sd=rounded(bootgain.std(axis=0), 4),
        ap_ratio=rounded(gain_ap, 3),
        test_ratio=rounded(np.median(ratio, axis=0)),
        test_corr=rounded(np.median(ratio * gain, axis=0)),
        residual_scale=rounded(robust(ratio * gain, axis=0)),
        target=rounded((obs * gain)[0], 2),
        delta=rounded(z, 2),
        scale_err=rounded(changes(obs * bootgain).std(axis=0), 2),
    )
    for name, xy in (("bright", stars), ("grid", grid), ("matched", grid[:200])):
        a = forced(xy, label, group, radius, order)
        data[name] = summary(changes(a * gain), z)
        data[name]["level"] = rounded(np.median(a, axis=0), 2)
    return data


def sensitivity(
    labels=("webb", "webb4", "hst", "three", "four", "one", "south"), groups=(0, 1, 2), short=True
):
    out = []
    for label in labels:
        for group in groups:
            if group and label != "webb" and short:
                continue
            for radius in (0.18, 0.22, 0.26):
                for order in (0, 1, 2):
                    _, _, g = reference(label, group, radius, order)
                    v = forced([[0, 0]], label, group, radius, order) * g
                    out.append(
                        [
                            label,
                            group,
                            radius,
                            order,
                            *rounded(v[0], 3),
                            *rounded(changes(v)[0], 3),
                        ]
                    )
    return out


def find_peaks(maps, kernel, radius=0.265):
    # Profile + tilted sky. A coarse search is followed by two local searches.
    keep = R < radius
    z = maps[:, keep].copy()
    a = np.column_stack([np.ones_like(X[keep]), X[keep], Y[keep]])
    proj = np.linalg.pinv(a)
    z -= (z @ proj.T) @ a.T
    grid = np.zeros((len(z), 2))
    for step, n in ((0.02, 10), (0.005, 3), (0.001, 3)):
        y, x = np.mgrid[-n : n + 1, -n : n + 1] * step
        offsets = np.column_stack([x.ravel(), y.ravel()])
        if n == 10:
            offsets = offsets[norm(offsets) <= 0.202]
            trial = interp(kernel, 26 + (XY[keep][None, :, :] - offsets[:, None, :]) / STEP)
            trial -= (trial @ proj.T) @ a.T
            score = (z @ trial.T) / norm(trial)[None, :]
            grid = offsets[np.argmax(score, axis=1)].copy()
        else:
            for i in range(0, len(z), 16):
                rows = slice(i, i + 16)
                points = grid[rows, None, :] + offsets[None, :, :]
                q = 26 + (XY[keep][None, None, :, :] - points[:, :, None, :]) / STEP
                trial = interp(kernel, q)
                trial -= (trial @ proj.T) @ a.T
                score = np.sum(trial * z[rows, None, :], axis=2) / norm(trial)
                grid[rows] += offsets[np.argmax(score, axis=1)]
    return grid


def add_pixel_sources(f, p, centers, offsets, amplitudes, rng):
    # Only signal within ~0.5 arcsec matters. Zero outside the profile footprint.
    delta = f.pixel(centers)
    origin = np.rint(delta).astype(int)
    n = int(np.ceil(np.max(np.abs(XY @ f.trans[:2])))) + 2
    yy, xx = np.mgrid[-n : n + 1, -n : n + 1]
    grid = np.stack((xx, yy), axis=-1)[None, :, :, :] + (origin - delta)[:, None, None, :]
    arr = np.zeros(grid.shape[:-1])
    for j, flux in enumerate(amplitudes):
        if flux > 0:
            d = (offsets[:, j] @ f.trans[:2])[:, None, None, :]
            arr += flux * np.maximum(0, p(grid - d))
    unit = f.phot * f.factor / f.exposure
    img = rng.poisson(arr / unit) * unit
    # Sample exactly like the real stars, including pixel phase and area.
    pix = XY @ f.trans[:2] + (delta - origin)[:, None, None, :] + n
    res = np.array([interp(z, xy) for z, xy in zip(img, pix)]) * (STEP / f.scale) ** 2
    return res - np.median(res[:, RING], axis=1)[:, None, None]


def displacements(data, model):
    maps = model.subtract(data)
    return np.stack([find_peaks(maps[k], model.cross[k]) for k in (0, 2)], axis=1)


def measure(group=1, late=120.0, n=200, raw=False, common_mas=6.0, differential_mas=3.0):
    frames, _ = prepare(group)
    _, held = prepare(3 - group)
    model = Matched(frames, group)
    baseline = Matched(frames)
    obs = displacements(baseline.stamps([[0, 0]]), baseline)[0]
    same = displacements(model.stamps([[0, 0]]), model)[0]
    sep = float(norm(obs[1] - obs[0]))
    bases = controls()[0][:n]
    scene = scene_for("webb")
    rng = np.random.default_rng(81520 + group)
    common = rng.normal(0, 0.001 * common_mas, (n, 2))
    relative = rng.normal(0, 0.001 * differential_mas, (n, 3, 2))
    data = []
    gains = []
    for k, (f, p, psf_stars) in enumerate(zip(frames, held, model.index)):
        assert not np.intersect1d(psf_stars, p.ix).size
        jitter = rng.normal(size=(n, 2)) * (0.004 if k < 4 else 0.006)
        offsets = scene[None, :, :] + (jitter + common)[:, None, :] + relative
        under = observed(f, bases)
        data.append(
            under
            + add_pixel_sources(
                f, p, bases, offsets, [270.0 if k < 3 else 0.0, 100.0, 125.0], rng
            )
        )
        if k >= 4:
            gains.append(
                [
                    add_pixel_sources(f, p, bases, offsets, np.eye(3)[j] * late, rng)
                    for j in range(3)
                ]
            )
    data = np.asarray(data)
    gains = np.asarray(gains)
    results = {}
    for j, name in enumerate(("return", "south", "east")):
        trial = data.copy()
        trial[4:] += gains[:, j]
        pos = displacements(trial, model)
        delta = pos[:, 1] - pos[:, 0]
        distance = norm(delta) * 1000.0
        if raw:
            results[name] = rounded(pos * 1000, 2)
            continue
        results[name] = dict(
            n=n,
            median_xy=rounded(np.median(delta, axis=0) * 1000, 2),
            median_mad=rounded(robust(delta, axis=0) * 1000, 2),
            sep_p16_50_68_84_95=rounded(np.percentile(distance, [16, 50, 68, 84, 95]), 2),
            as_close=int(np.sum(distance <= sep * 1000.0 + 1e-8)),
            as_close_split=int(np.sum(distance <= norm(same[1] - same[0]) * 1000.0 + 1e-8)),
        )
    return dict(
        group=group,
        late=late,
        n=n,
        obs=rounded(obs * 1000, 2),
        sep=round(sep * 1000.0, 2),
        obs_split=rounded(same * 1000, 2),
        sep_split=round(float(norm(same[1] - same[0])) * 1000.0, 2),
        results=results,
    )


def measurements_table():
    frames, profiles = prepare()
    scene = scene_for("webb")
    pts, vec, gain = reference()
    table = []
    for k, (f, p) in enumerate(zip(frames, profiles)):
        parts, rss, n, error = fit_batch(f, p, [[0.0, 0.0]], scene)
        d, z, good, w = geometry(f, [[0.0, 0.0]], 0.22)
        inner = norm(d - scene[0] @ f.trans[:2]) * f.scale < 0.12
        table.append(
            dict(
                root=f.root,
                date=f.date,
                seconds=f.exposure,
                pix=round(float(f.scale) * 1000.0, 3),
                nprofile=len(p.ix),
                shift=f.registration,
                ap_scale=round(float(f.phot), 6),
                profile_scale=round(float(gain[k]), 6),
                ncore=int(inner.sum()),
                badcore=int((inner & ~good).sum()),
                wmin=round(float(np.min(w[inner])), 3),
                fitted_pixels=int(n[0]),
                rms=round(float(np.sqrt(rss[0] / (n[0] - parts.shape[1]))), 3),
                raw=rounded(parts[0, :3], 5),
                fitted=rounded(parts[0, :3] * gain[k], 5),
                aperture=rounded([f.aperture([0.0, 0.0], r) for r in (0.08, 0.12, 0.16)], 4),
            )
        )
    f = webb()
    return dict(
        rows=table,
        webb=dict(
            shifts=f.registration,
            root=f.root,
            date=f.date,
            scene_mas=rounded(scene * 1000, 4),
            separations=rounded(norm(scene[1:] - scene[0]) * 1000, 4),
        ),
    )


def checks():
    frames, profiles = prepare()
    scene = scene_for("webb")
    v = forced([[0.0, 0.0]])[0] * reference()[2]
    row = changes(v[None, :])[0]
    discrepancies = []
    for source in (0, 1, 2):
        for direction in ([1.0, 0.0], [-1.0, 0.0], [0.0, 1.0], [0.0, -1.0]):
            for shift in (0.010, 0.020):
                altered = scene.copy()
                altered[source] += np.array(direction) * shift
                pts = reference()[0][::2]
                locations = np.vstack(([[0.0, 0.0]], pts))
                flux = np.column_stack(
                    [
                        fit_batch(f, p, locations, altered)[0][:, 0]
                        for f, p in zip(frames, profiles)
                    ]
                )
                ref = flux[1:]
                g = 1.0 / np.median(ref / ref[:, :3].mean(axis=1)[:, None], axis=0)
                out = changes((flux[0] * g)[None, :])[0]
                discrepancies.append(
                    [source, *rounded(np.array(direction) * shift * 1000, 1), *rounded(out, 3)]
                )
    return dict(
        delta=rounded(row, 3),
        drop_early=rounded([np.delete(v[:3], k).mean() - v[3] for k in range(3)], 3),
        drop_late=rounded([np.delete(v[4:], k).mean() - v[3] for k in range(4)], 3),
        shifted=discrepancies,
    )


def positive():
    records = []
    for f in load("H"):
        records.append(
            dict(
                root=f.root,
                reg=f.registration,
                ap=rounded([f.aperture([0.0, 0.0], r) for r in (0.08, 0.12, 0.16)], 3),
            )
        )
    return records
