"""Filter-by-filter photometry for the published field source 10081."""

from datetime import date
from functools import lru_cache

import numpy as np
import archive
import photometry as p
import scene
import contrast
import validation as v

V = ("ic1394020", "ic130c020", "icuq03020")
I = (p.VISITS[0], p.VISITS[2], p.VISITS[3])
JW = p.WEBB
FIX = contrast.ORIGIN
BANDS = {"F555W": V, "F814W": I}
RADII = (0.08, 0.12, 0.16)


def stage(names):
    scene.prior()
    archive.TRANSFERS.clear()
    for name in names:
        archive.visit(name, "B", True)
    assert not archive.TRANSFERS
    frames = [p.Frame(root) for root in names]
    ref = frames[0]
    assert ref.root == I[0]
    for f in frames:
        f.align(ref)
        assert (
            f.registration[0] >= 7
            and f.registration[2] >= 2
            and f.registration[-2] < 50
        )
        assert p.norm(ref.cat[f.standards[0]]).min() > 0.9
        f.phot = 1.0
        assert f.filter in ("F814W", "F555W", "F115W", "F444W")
    return frames


def mask(f, q=FIX):
    xy = f.pixel(q)
    edge = np.minimum(xy, np.array(f.img.shape[::-1]) - 1 - xy).min() * f.scale
    assert edge > 1.0
    d, z, ok, wt = p.geometry(f, [q], 0.65)
    r = p.norm(d[0]) * f.scale
    inner = r <= 0.22
    return dict(
        inside=float(edge),
        good=int(np.count_nonzero(ok[0] & inner)),
        pixels=int(inner.sum()),
        minimum_weight=float(wt[0, inner].min()),
        median_weight=float(np.median(wt[0, inner])),
        sky=int((ok[0] & (r >= 0.35) & (r <= 0.60)).sum()),
    )


def frame_summary(f):
    dist = p.norm(f.cat - FIX)
    ix = np.argsort(dist)[:4]
    spots = [[float(x) for x in (*f.cat[k], f.stars[k, 2], dist[k])] for k in ix]
    return dict(
        root=f.root,
        filter=f.filter,
        date=f.date,
        exposure=f.exposure,
        scale=f.scale,
        gain=float(f.phot),
        scatter=float(f.sigma),
        count=len(f.cat),
        factor=float(f.factor),
        registration=f.registration,
        mask=mask(f),
        neighbors=spots,
        aperture=[float(f.aperture(FIX, x)) for x in RADII],
        at_census=float(f.aperture(np.zeros(2))),
    )


def field(frames, pts, rad=0.12):
    return np.column_stack(
        [np.array([f.aperture(q, rad) for q in pts]) for f in frames]
    )


def calibration(frames):
    first = frames[0]
    spots = v.valid_centers(frames, first.cat[p.norm(first.cat) > 0.9])
    raw = field(frames, spots)
    chosen = np.flatnonzero(np.all((raw > 250) & (raw < 5000), axis=1))
    chosen = chosen[np.argsort(spots[chosen, 0])]
    assert len(chosen) >= 24
    stars = spots[chosen]
    kept = raw[chosen]
    ratios = kept[:, 0:1] / kept
    gain = np.median(ratios, axis=0)
    assert np.max(np.abs(gain - 1.0)) < 0.4
    splits = []
    for g in (0, 1):
        a = np.median(ratios[g::2], axis=0)
        b = kept[1 - g :: 2]
        relative = b * a / b[:, :1]
        splits.append(
            dict(
                n=len(b),
                gain=a.tolist(),
                median=np.median(relative, axis=0).tolist(),
                scatter=p.robust(relative, axis=0).tolist(),
            )
        )
    info = dict(n=len(kept), gains=gain.tolist(), splits=splits)
    return info, stars, kept


@lru_cache(None)
def optical():
    stack = stage(I + V)
    calibrated = {}
    companions = {}
    for label, seq in [("F814W", stack[:3]), ("F555W", stack[3:])]:
        raw = [frame_summary(f) for f in seq]
        assert all(f.filter == label for f in seq)
        for visit in raw:
            assert visit["mask"]["pixels"] == visit["mask"]["good"], visit
        info, stars, flux = calibration(seq)
        for f, gain in zip(seq, info["gains"], strict=True):
            f.phot = gain
        assert len(seq) == 3
        models = [p.Profile(f) for f in seq]
        assert all(
            p.norm(f.cat[m.ix]).min() > 1.0 for f, m in zip(seq, models, strict=True)
        )
        calibrated[label] = (seq, models, raw, info)
        companions[label] = dict(xy=stars, flux=flux)
    return calibrated, companions


def stellar_test(frames, models, controls):
    xy = controls["xy"]
    flux = controls["flux"]
    fits = np.column_stack(
        [
            p.fit_batch(f, m, xy, scene.SINGLE)[0][:, 0]
            for f, m in zip(frames, models, strict=True)
        ]
    )
    calibrated = flux * np.array([f.phot for f in frames])
    ratio = fits / calibrated
    return dict(
        n=len(xy),
        n_positive=np.sum(fits > 0, axis=0).tolist(),
        ratio=np.median(ratio, axis=0).tolist(),
        spread=p.robust(ratio, axis=0).tolist(),
        example=dict(
            xy=xy[len(xy) // 2].tolist(),
            ap=calibrated[len(xy) // 2].tolist(),
            model=fits[len(xy) // 2].tolist(),
        ),
    )


def optical_table():
    calibrated, companions = optical()
    summary = {}
    data = {}
    for name, (frames, models, raw, info) in calibrated.items():
        rows = []
        for f, m, r in zip(frames, models, raw, strict=True):
            b = contrast.balance(f, m)
            variants = {
                f"{rad:.2f}_{order}": scene.estimate(f, m, FIX, rad, order)["amplitude"]
                for rad in (0.16, 0.22, 0.28)
                for order in (0, 1, 2)
            }
            options = []
            for g in (1, 2):
                fold = p.Profile(f, g)
                options.append(
                    dict(n=len(fold.ix), fit=scene.estimate(f, fold, FIX)["amplitude"])
                )
            x = frame_summary(f)
            x.update(
                raw_aperture=r["aperture"],
                profile_stars=len(m.ix),
                decomposition=b,
                raw_fit=b["fit"] / f.phot,
                fit=b["fit"],
                variants=variants,
                folds=options,
                free=scene.locator([f], [m], [0]),
            )
            rows.append(x)
        summary[name] = dict(
            calibration=info,
            rows=rows,
            stars=stellar_test(frames, models, companions[name]),
        )
        for key, value in companions[name].items():
            data[name + "_" + key] = value
    pairs = []
    for visual, red in zip(
        summary["F555W"]["rows"], summary["F814W"]["rows"], strict=True
    ):
        days = (
            date.fromisoformat(red["date"]) - date.fromisoformat(visual["date"])
        ).days
        pairs.append(
            dict(
                delay=days,
                v=visual["fit"],
                i=red["fit"],
                v_ap=visual["aperture"][1],
                i_ap=red["aperture"][1],
                delta=visual["fit"] - red["fit"],
            )
        )
    assert [r["delay"] for r in pairs] == [7, 7, 0]
    return (
        dict(position=scene.POS, center=FIX.tolist(), comparisons=pairs, bands=summary),
        data,
    )


def choose(frames, count=200):
    y, x = np.mgrid[-26:27, -26:27]
    q = np.column_stack((x.ravel(), y.ravel())) * 0.55 + [0.171, -0.113]
    xy = v.valid_centers(frames, q[p.norm(q - FIX) > 1.0])
    assert len(xy) >= count
    xy = np.vstack((FIX, xy))
    features = []
    for f in frames:
        measures = np.vstack(
            [contrast.feature_set(f, xy[i : i + 64]) for i in range(0, len(xy), 64)]
        )
        assert np.isfinite(measures).all()
        features.append(measures)
    arr = np.stack(features, axis=1)
    sky = arr[:, :, :3].reshape(len(xy), -1)
    width = np.maximum(0.01, p.robust(sky[1:], axis=0))
    distance = p.norm((sky - sky[0]) / width)
    pick = 1 + np.argsort(distance[1:], kind="stable")[:count]
    return xy, arr, pick


def controls():
    datasets = {}
    info = {}
    main, _ = optical()
    for name, (frames, models, _, _) in main.items():
        xy, feat, pick = choose(frames)
        fit = np.column_stack(
            [
                p.fit_batch(f, m, xy, scene.SINGLE)[0][:, 0]
                for f, m in zip(frames, models, strict=True)
            ]
        )
        result = {}
        for tag, a in (("model", fit), ("aperture", feat[:, :, 3])):
            change = a[:, :2].mean(axis=1) - a[:, 2]
            first = a[:, 0] - a[:, 1]
            result[tag] = dict(
                real=a[0].tolist(),
                drop=float(change[0]),
                early_step=float(first[0]),
                middle=contrast.describe(a[pick, 2], a[0, 2]),
                adjusted=contrast.describe(change[pick], change[0]),
                season=contrast.describe(first[pick], first[0]),
                full=contrast.describe(change[1:], change[0]),
            )
        info[name] = dict(n=len(xy) - 1, matched=len(pick), **result)
        for k, value in [("xy", xy), ("features", feat), ("pick", pick), ("fits", fit)]:
            datasets[name + "_" + k] = value
    return info, datasets


def injection(group):
    full, _ = optical()
    frames, models, _, _ = full["F555W"]
    xy, feat, pick = choose(frames)
    vals = [0, 85, 170, 340]
    rng = np.random.default_rng(2026122500 + group)
    centers = xy[pick]
    f = frames[2]
    source = p.Profile(f, 3 - group)
    fit = p.Profile(f, group)
    assert not set(source.ix) & set(fit.ix)
    target = [scene.estimate(f, fit, FIX)["amplitude"], float(f.aperture(FIX))]
    d, z, ok, _ = p.geometry(f, centers, 0.31)
    r = p.norm(d) * f.scale
    use = (r <= 0.22) & ok
    row = p.design(f, fit, d, scene.SINGLE, 1) * use[:, :, None]
    linear = np.linalg.pinv(row)[:, 0, :]
    area = p.disk(d[:, :, 0], d[:, :, 1], 0.12 / f.scale)
    assert np.all(ok[area > 0])
    jitter = rng.normal(0, 0.009, centers.shape)
    injected = np.maximum(0.0, source(d - (jitter @ f.trans[:2])[:, None, :]))
    unit = f.factor * f.phot / f.exposure
    output = []
    for value in vals:
        extra = rng.poisson(injected * value / unit) * unit
        amp = np.sum(linear * (z + extra), axis=1)
        aperture = feat[pick, 2, 3] + np.sum(area * extra, axis=1)
        output.append(np.column_stack([amp, aperture]))
    samples = np.array(output)
    details = []
    for k, value in enumerate(vals):
        entry = dict(flux=value)
        for j, tag in enumerate(("fit", "aperture")):
            col = samples[k, :, j]
            base = samples[0, :, j]
            level = float(np.percentile(base, 95))
            entry[tag] = dict(
                p95=level,
                above=int((col > level).sum()),
                recovered=contrast.describe(col, target[j]),
                increment=contrast.describe(col - base, value),
            )
        details.append(entry)
    return dict(fold=group, n=len(centers), target=target, tests=details), dict(
        pick=pick, samples=samples
    )
