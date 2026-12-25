"""Position-matched NIRCam checks at the F814W centre of source 10081."""

from functools import lru_cache
import numpy as np
import colors
import effective as ir
import photometry as p
import scene
import contrast

CENTER = colors.FIX
SHORT, LONG = colors.JW


@lru_cache(1)
def registered():
    ref, short, direct = colors.stage((colors.I[0], SHORT, LONG))
    via = p.Frame(LONG)
    via.align(short)
    assert via.registration[-2] < 50 and p.norm(short.cat[via.standards[0]]).min() > 0.9
    assert direct.date == via.date == short.date == "2022-11-05"
    return ref, short, via, direct


def geometry():
    ref, short, via, direct = registered()
    summaries = {}
    outputs = {}
    for key, f, anchor in [
        ("f115", short, ref),
        ("via", via, short),
        ("direct", direct, ref),
    ]:
        summary = colors.frame_summary(f)
        i, j, h, k = f.standards
        diff = f.cat[k] - anchor.cat[h]
        assert len(diff) == f.registration[2] and len(diff) > 1
        summary["stars"] = len(p.psf_indices(f))
        summary["isolated"] = len(ir.candidates(f))
        summary["offset_mas"] = (np.median(diff, axis=0) * 1000).tolist()
        summary["at"] = f.pixel(CENTER).tolist()
        summary["radius"] = p.norm(f.cat - CENTER).min()
        outputs[key + "_residuals"] = diff
        summaries[key] = summary
    shift = direct.sky_xy(via.pixel(CENTER)) - CENTER
    return dict(frames=summaries, direct_minus_via_mas=(shift * 1000).tolist()), outputs


def template(f, group=0):
    indices = ir.candidates(f)
    idx = indices if not group else indices[group - 1 :: 2]
    radius, aperture = (0.22, 0.12) if f.root == SHORT else (0.32, 0.16)
    return ir.Empirical(f, idx, aperture), idx, radius, aperture


def locations(f):
    y, x = np.mgrid[-15:16, -15:16]
    points = np.stack((x.ravel() * 0.55 + 0.171, y.ravel() * 0.55 - 0.113), axis=1)
    pix = f.pixel(points)
    edge = np.minimum(pix, np.array(f.img.shape[::-1]) - 1 - pix).min(axis=1) * f.scale
    points = points[(p.norm(points - CENTER) > 1.0) & (edge > 1.02)]
    points = np.vstack((CENTER, points))
    d, z, good, _ = p.geometry(f, points, 0.63)
    radius = p.norm(d) * f.scale
    clean = np.all(good | (radius > 0.40), axis=1)
    assert clean[0]
    ann = np.where(good & (radius >= 0.35) & (radius <= 0.60), z, np.nan)
    sky = np.column_stack(
        (np.nanmedian(ann, axis=1), np.log(np.maximum(0.01, p.robust(ann, axis=1))))
    )
    clean &= np.isfinite(sky).all(axis=1)
    keep = np.flatnonzero(clean)[1:]
    assert len(keep) >= 200, len(keep)
    g = p.norm((sky[keep] - sky[0]) / np.maximum(0.01, p.robust(sky[keep], axis=0)))
    selected = keep[np.argsort(g)[:200]]
    return points[selected], sky[selected]


def evaluate(f):
    m, ix, rad, ap = template(f)
    xy, levels = locations(f)
    allxy = np.vstack((CENTER, xy))
    rows = []
    for r in ((0.16, 0.22, 0.28) if f.root == SHORT else (0.25, 0.32, 0.39)):
        for k in range(3):
            rows.append([r, k, scene.estimate(f, m, CENTER, r, k)["amplitude"]])
    amplitude = p.fit_batch(f, m, allxy, scene.SINGLE, rad, 1)[0][:, 0]
    measurements = np.column_stack(
        [amplitude, *[colors.field([f], allxy, r)[:, 0] for r in colors.RADII]]
    )
    assert np.isfinite(measurements).all()
    check = np.array([f.aperture(q, ap) for q in f.cat[ix]])
    estimate = p.fit_batch(f, m, f.cat[ix], scene.SINGLE, rad, 1)[0][:, 0]
    used = np.isfinite(check) & (check > 0) & np.isfinite(estimate)
    assert used.sum() >= 6
    ratio = estimate[used] / check[used]
    details = dict(
        amplitude=float(amplitude[0]),
        fit_radius=rad,
        profile_aperture=ap,
        variants=rows,
        stars=dict(
            n=int(used.sum()),
            positive=int((estimate[used] > 0).sum()),
            ratio=float(np.median(ratio)),
            scatter=float(p.robust(ratio)),
        ),
        checks={
            tag: dict(
                target=float(values[0]),
                empirical=contrast.describe(values[1:], values[0]),
            )
            for tag, values in zip(
                ("model", ".08", ".12", ".16"), measurements.T, strict=True
            )
        },
    )
    return details, dict(xy=allxy, conditions=levels, readings=measurements)


def measure():
    _, s, a, b = registered()
    info = {}
    arrays = {}
    for name, f in [("f115", s), ("via", a), ("direct", b)]:
        info[name], raw = evaluate(f)
        arrays.update({name + "_" + k: v for k, v in raw.items()})
    return info, arrays


def control(group):
    assert group in (1, 2)
    ref, short, via, direct = registered()
    details = {}
    arrays = {}
    rng = np.random.default_rng(1008100 + group)
    for name, f, anchor in [
        ("f115", short, ref),
        ("via", via, short),
        ("direct", direct, ref),
    ]:
        model, ix, rad, ap = template(f, group)
        truth, other, _, _ = template(f, 3 - group)
        assert not set(ix) & set(other)
        locations_, _ = locations(f)
        d, z, good, _ = p.geometry(f, locations_, rad)
        basis = p.design(f, model, d, scene.SINGLE, 1)
        op = np.linalg.pinv(basis * good[:, :, None])[:, 0, :]
        offsets = f.cat[f.standards[3]] - anchor.cat[f.standards[2]]
        assert len(offsets) >= 10
        delta = offsets[rng.integers(0, len(offsets), len(locations_))]
        synth = np.maximum(0.0, truth(d - (delta @ f.trans[:2])[:, None, :]))
        raw_ap = np.array([f.aperture(q, ap) for q in locations_])
        area = p.disk(d[:, :, 0], d[:, :, 1], ap / f.scale)
        used = scene.estimate(f, model, CENTER, rad, 1)["amplitude"]
        data = []
        # The sky already includes real light and detector noise. These additions
        # probe transfer and alignment, without another realization of shot noise.
        fluxes = (0.0, 40.0, 80.0, 160.0, 320.0)
        tests = []
        for value in fluxes:
            added = synth * value
            signal = np.sum(op * (z + added), axis=1)
            apertures = raw_ap + (added * area).sum(axis=1)
            sample = np.column_stack([signal, apertures])
            data.append(sample)
            base = data[0]
            entry = {}
            for i, method in enumerate(("profile", "aperture")):
                threshold = float(np.percentile(base[:, i], 95))
                entry[method] = dict(
                    above=int((sample[:, i] > threshold).sum()),
                    p95=threshold,
                    median_shift=float(np.median(sample[:, i] - base[:, i])),
                )
            tests.append(dict(added=value, **entry))
        details[name] = dict(
            samples=len(locations_),
            training=len(ix),
            truth=len(other),
            target=used,
            jitter_mas=np.percentile(p.norm(delta) * 1000, [50, 90]).tolist(),
            tests=tests,
            sky=contrast.describe(data[0][:, 0], used),
        )
        arrays[name] = np.stack(data)
        arrays[name + "_delta"] = delta
    return details, arrays
