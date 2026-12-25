"""Can the same image produce a faint aperture and a substantial point-source contrast?"""

from functools import lru_cache
import numpy as np
import photometry as p
import validation as v
import scene

ORIGIN = np.array([0.016, -0.006])
RINGS = ((0.15, 0.25), (0.24, 0.34), (0.35, 0.60), (0.61, 1.0))
TYPES = ("model", "aperture", "gap")
GROUPS = {"early": slice(0, 3), "middle": slice(3, 4), "late": slice(4, 8)}


@lru_cache(None)
def suite():
    frames = scene.optical()
    models = [p.Profile(f) for f in frames]
    early = scene.locator(frames, models, range(3))
    assert np.allclose(ORIGIN, np.array(early["offset_mas"]) / 1000)
    return frames, models


def level(f, z, mask):
    assert mask.sum() >= 15
    ring = z[mask]
    for _ in range(3):
        m = np.median(ring)
        ring = ring[np.abs(ring - m) < 3 * max(p.robust(ring), f.sigma * f.phot)]
    return float(np.median(ring)), len(ring)


def balance(f, prof, center=ORIGIN):
    d, z, ok, _ = p.geometry(f, [center], 1.01)
    z, d, ok = z[0], d[0], ok[0]
    r = p.norm(d) * f.scale
    area = p.disk(d[:, 0], d[:, 1], 0.12 / f.scale)
    count = float(area.sum())
    assert np.all(ok[area > 0])
    design = p.design(f, prof, d[None, :, :], scene.SINGLE, 1)[0]
    keep = (r <= 0.22) & ok
    visible = design[keep]
    pars = np.linalg.pinv(visible) @ z[keep]
    flux = float(pars[0])
    local = design[:, 1:] @ pars[1:]
    star = design[:, 0] * flux
    tr = float(design[:, 0] @ area)
    delivered = float(star @ area)
    rest = float((z - local - star) @ area)
    near = p.norm(f.cat - center)
    nbors = f.cat[(near > 0.19) & (near < 0.73)]
    xy = f.sky_xy(d + f.pixel(center))
    protected = np.ones(len(r), bool)
    for q in nbors:
        protected &= p.norm(xy - q) > 0.115
    variants = []
    for i, (inner, outer) in enumerate(RINGS):
        mask = (r >= inner) & (r <= outer) & ok
        sky, n = level(f, z, mask)
        aperture = float(f.aperture(center, sky=(inner, outer)))
        delta = float((local - sky) @ area)
        assert abs(delivered + delta + rest - aperture) < 0.0001
        variants.append(
            dict(
                band=[inner, outer],
                sky=sky,
                n=n,
                background_term=delta,
                aperture=aperture,
            )
        )
        if i == 2:
            clean, nc = level(f, z, mask & protected)
            masked = dict(
                n=nc, detected=len(nbors), sky=clean, aperture=float((z - clean) @ area)
            )
    assert abs(scene.estimate(f, prof, center)["amplitude"] - flux) < 0.001
    return dict(
        root=f.root,
        plate_scale=f.scale,
        area=count,
        fit=flux,
        throughput=tr,
        profile=delivered,
        residual=rest,
        plane=float(local @ area / count),
        rings=variants,
        masked=masked,
        inner_outer=float(variants[0]["aperture"] - variants[2]["aperture"]),
    )


def diagnostics():
    frames, models = suite()
    rows = [balance(f, model) for f, model in zip(frames, models, strict=True)]
    epochs = {}
    for name, slice_ in GROUPS.items():
        items = rows[slice_]
        estimates = {
            k: float(np.mean([r[k] for r in items]))
            for k in ("fit", "profile", "residual", "inner_outer")
        }
        estimates["rings"] = np.mean(
            [[b["aperture"] for b in row["rings"]] for row in items], axis=0
        ).tolist()
        estimates["background"] = float(
            np.mean([r["rings"][2]["background_term"] for r in items])
        )
        estimates["clean"] = float(np.mean([r["masked"]["aperture"] for r in items]))
        epochs[name] = estimates
    return dict(epochs=epochs, visits=rows)


def grid(frames):
    ref = frames[0]
    left = ref.sky_xy(
        np.array(
            [
                [0, 0],
                [0, ref.img.shape[0] - 1],
                [ref.img.shape[1] - 1, 0],
                np.array(ref.img.shape[::-1]) - 1,
            ]
        )
    )
    a, b = np.floor(left.min(axis=0) / 0.55).astype(int)
    c, d = np.ceil(left.max(axis=0) / 0.55).astype(int)
    y, x = np.mgrid[b : d + 1, a : c + 1]
    xy = np.column_stack([x.ravel(), y.ravel()]) * 0.55 + [0.171, -0.113]
    xy = v.valid_centers(frames, xy[p.norm(xy - ORIGIN) > 1])
    assert len(xy) > 200
    return np.vstack((ORIGIN, xy))


def feature_set(f, pts):
    q, z, good, _ = p.geometry(f, pts, 0.61)
    dist = p.norm(q) * f.scale

    def sample(lo, hi):
        return np.where((dist >= lo) & (dist <= hi) & good, z, np.nan)

    ext = sample(0.35, 0.60)
    for _ in range(3):
        med = np.nanmedian(ext, axis=1, keepdims=True)
        width = np.maximum(p.robust(ext, axis=1), f.sigma * f.phot)
        ext = np.where(np.abs(ext - med) < 3 * width[:, None], ext, np.nan)
    sky = np.nanmedian(ext, axis=1)
    # No pixel inside 0.24 arcsec enters these matching features.
    outer = sample(0.24, 0.60)
    local = np.nanmedian(sample(0.24, 0.34), axis=1)
    features = np.column_stack(
        [sky, np.log(np.maximum(0.01, p.robust(outer, axis=1))), local - sky]
    )
    area = p.disk(q[:, :, 0], q[:, :, 1], 0.12 / f.scale)
    assert np.all(good[area > 0])
    aperture = ((z - sky[:, None]) * area).sum(axis=1)
    return np.column_stack([features, aperture])


@lru_cache(1)
def sample():
    frames, _ = suite()
    xy = grid(frames)
    values = []
    for f in frames:
        batches = [feature_set(f, xy[i : i + 64]) for i in range(0, len(xy), 64)]
        vals = np.concatenate(batches)
        assert np.isfinite(vals).all()
        assert abs(vals[0, -1] - f.aperture(ORIGIN)) < 0.001
        values.append(vals)
    visits = np.array(values)
    late = np.mean(visits[4:], axis=0)
    spread = np.maximum(p.robust(late[1:, :3], axis=0), [1.0, 0.10, 0.5])
    separation = np.sum(((late[1:, :3] - late[0, :3]) / spread) ** 2, axis=1)
    positions = {
        "all": np.arange(1, len(xy)),
        "sky": 1 + np.argsort(separation)[:200],
        "sky_ap": 1
        + np.argsort(separation + ((late[1:, 3] - late[0, 3]) / 75) ** 2)[:200],
    }
    return xy, visits, positions


def describe(a, target):
    return dict(
        median=float(np.median(a)),
        n=len(a),
        sd=float(np.std(a, ddof=1)),
        robust=float(p.robust(a)),
        high=int(np.sum(a >= target)),
        low=int(np.sum(a <= target)),
        q=np.percentile(a, [2.5, 16, 84, 97.5]).tolist(),
    )


def controls():
    frames, models = suite()
    xy, visits, sets = sample()
    results = {}
    rows = {
        "xy": xy,
        "aperture": visits[:, :, 3].T,
        "conditions": visits[4:, :, :3].mean(axis=0),
    }
    for g in (0, 1, 2):
        selected = models if g == 0 else [p.Profile(f, g) for f in frames]
        series = []
        diagnostics = []
        for f, prof in zip(frames, selected, strict=True):
            values, rss, n, gain = p.fit_batch(f, prof, xy, scene.SINGLE)
            series.append(values[:, 0])
            diagnostics.append(np.sqrt(rss / (n - 4)) / (f.sigma * f.phot))
        mat = np.column_stack(series)
        rows[f"profile{g}"] = mat
        rows[f"noise{g}"] = np.column_stack(diagnostics)
        model = mat[:, 4:].mean(axis=1)
        ap = rows["aperture"][:, 4:].mean(axis=1)
        gap = model - ap
        report = {}
        for name, idx in sets.items():
            a = {
                key: describe(col[idx], col[0])
                for key, col in zip(TYPES, (model, ap, gap), strict=True)
            }
            a["both"] = int(np.sum((model[idx] >= model[0]) & (gap[idx] >= gap[0])))
            a["halves"] = int(
                np.sum(
                    (mat[idx, 4:6].mean(axis=1) >= mat[0, 4:6].mean())
                    & (mat[idx, 6:8].mean(axis=1) >= mat[0, 6:8].mean())
                )
            )
            report[name] = a
        results[str(g)] = dict(
            target=[float(model[0]), float(ap[0]), float(gap[0])],
            halves=[float(mat[0, 4:6].mean()), float(mat[0, 6:8].mean())],
            tests=report,
        )
    return (
        dict(sets={key: idx.tolist() for key, idx in sets.items()}, estimates=results),
        rows,
    )


def trial(group):
    frames, _ = suite()
    xy, visits, sets = sample()
    chosen = sets["sky"]
    pts = xy[chosen]
    rng = np.random.default_rng(20261225 + group)
    inputs = [0, 85, 170]
    common = rng.normal(0, 0.006, pts.shape)
    series = []
    for f in frames[4:]:
        truth = p.Profile(f, 3 - group)
        learned = p.Profile(f, group)
        assert not set(truth.ix).intersection(learned.ix)
        delta, z, ok, _ = p.geometry(f, pts, 0.28)
        r = p.norm(delta) * f.scale
        area = p.disk(delta[:, :, 0], delta[:, :, 1], 0.12 / f.scale)
        valid = ok & (r <= 0.22)
        a = p.design(f, learned, delta, scene.SINGLE, 1)
        op = np.linalg.pinv(a * valid[:, :, None])[:, 0, :]
        jitter = common + rng.normal(0, 0.006, pts.shape)
        injected = np.maximum(0.0, truth(delta - (jitter @ f.trans[:2])[:, None, :]))
        unit = f.phot * f.factor / f.exposure
        assert unit > 0
        app = visits[4 + len(series), chosen, 3]
        fits = []
        for value in inputs:
            noise = rng.poisson(injected * value / unit) * unit
            model = np.sum(op * (z + noise), axis=1)
            aperture = app + np.sum(noise * area, axis=1)
            fits.append(np.column_stack([model, aperture]))
        series.append(fits)
    data = np.array(series)
    reference = np.array(
        [
            scene.estimate(f, p.Profile(f, group), ORIGIN)["amplitude"]
            for f in frames[4:]
        ]
    )
    target = [reference.mean(), visits[4:, 0, 3].mean()]
    totals = data.mean(axis=0)
    details = []
    for i, k in enumerate(inputs):
        reply = {}
        for j, label in enumerate(TYPES[:2]):
            base = totals[0, :, j]
            obs = totals[i, :, j]
            reply[label] = dict(
                estimate=describe(obs, target[j]),
                net=describe(obs - base, k),
                above_95_of_zero=int(np.sum(obs > np.percentile(base, 95))),
            )
        details.append(dict(truth=k, **reply))
    return dict(group=group, target=list(map(float, target)), inputs=details), data
