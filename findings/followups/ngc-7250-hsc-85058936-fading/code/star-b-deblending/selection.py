"""Does the low-state selection explain the return? Additional shared-field tests."""

import numpy as np
import photometry as phot
import validation as val

PRIMARY = (0.22, 1)
GEOMETRIES = [(r, p) for r in (0.18, 0.22, 0.26) for p in (0, 1, 2)]


def inject(f, truth, visit, centers, source, rng, pos, z):
    # Use the same jittered stars and the same noisy pixels for every fit.
    jitter = rng.normal(size=(len(centers), 2)) * (0.004 if visit < 4 else 0.006)
    delta = (source + jitter[:, None, :]) @ f.trans[:2]
    expectation = np.zeros_like(z)
    for j, flux in enumerate((270.0 if visit < 3 else 0.0, 100.0, 125.0)):
        expectation += np.maximum(0.0, truth(pos - delta[:, j, None, :])) * flux
    unit = f.phot * f.factor / f.exposure
    return z + rng.poisson(expectation / unit) * unit


def distance(f, delta, z, valid):
    radius = phot.norm(delta) * f.scale
    ann = np.where((radius >= 0.24) & valid, z, np.nan)
    sky = np.nanmedian(ann, axis=1)
    rms = phot.robust(ann, axis=1)
    aperture = np.sum(np.where((radius < 0.12) & valid, z - sky[:, None], 0.0), axis=1)
    dist = ((sky - sky[0]) / max(5.0, abs(sky[0]) * 0.3)) ** 2
    dist += (np.log(np.maximum(rms, 0.01) / rms[0]) / np.log(1.5)) ** 2
    combined = dist + ((aperture - aperture[0]) / 100.0) ** 2
    assert np.isfinite(combined).all()
    return dist[1:], combined[1:], aperture


def measurements(group):
    (frames, learned), (_, withheld) = phot.prepare(group), phot.prepare(3 - group)
    grid = val.controls()[0]
    calibrators = val.candidates()[::2]
    first = len(calibrators) + 1
    places = np.vstack(([[0.0, 0.0]], calibrators, grid))
    scene = phot.scene_for("webb")
    rng = np.random.default_rng(17250 + group)
    common = rng.normal(0.0, 0.006, (len(grid), 1, 2))
    relative = rng.normal(0.0, 0.003, (len(grid), 3, 2))
    source = scene[None, :, :] + common + relative
    flux = np.zeros((len(GEOMETRIES), len(places), len(frames)))
    error = 0.0
    for k, (f, train, truth) in enumerate(zip(frames, learned, withheld, strict=True)):
        assert not np.intersect1d(train.ix, truth.ix).size
        radius = 0.42 if k == 3 else 0.26
        d, z, good, _ = phot.geometry(f, places, radius)
        z[first:] = inject(f, truth, k, grid, source, rng, d[first:], z[first:])
        if k == 3:
            trials = np.r_[0, first : len(places)]
            sky, combined, aperture = distance(f, d[trials], z[trials], good[trials])
        radii = phot.norm(d) * f.scale
        trim = np.any(radii <= 0.26, axis=0)
        matrix = phot.design(f, train, d[:, trim], scene, 2)
        nterms = [4, 6, 9]
        for j, (r, order) in enumerate(GEOMETRIES):
            use = good[:, trim] & (radii[:, trim] <= r)
            a = matrix[:, :, : nterms[order]] * use[:, :, None]
            at = np.swapaxes(a, -2, -1)
            rhs = at @ z[:, trim, None]
            fit = np.linalg.solve(at @ a, rhs)[:, 0, 0]
            direct = phot.fit_batch(f, train, places[:first], scene, r, order)[0][:, 0]
            error = max(error, float(np.max(np.abs(fit[:first] - direct))))
            assert np.allclose(fit[:first], direct, atol=1e-6, rtol=1e-10)
            flux[j, :, k] = fit
    assert np.isfinite(flux).all()
    training = flux[:, 1:first]
    gain = 1.0 / np.median(training / training[:, :, :3].mean(axis=2, keepdims=True), axis=1)
    flux *= gain[:, None, :]
    nominal = flux[GEOMETRIES.index(PRIMARY)]
    observed = val.forced([[0, 0]], group=group)[0] * val.reference(group=group)[2]
    assert np.allclose(nominal[0], observed, atol=1e-6)
    matched = combined + ((nominal[first:, :3].mean(axis=1) - observed[:3].mean()) / 50.0) ** 2
    matched += ((nominal[first:, 3] - observed[3]) / 30.0) ** 2
    groups = {
        "all": np.arange(len(grid)),
        "original": np.arange(200),
        "sky_only": np.argsort(sky)[:200],
        "after": np.argsort(combined)[:200],
        "early": np.argsort(matched)[:200],
    }
    pools = {}
    for key, indices in groups.items():
        x = nominal[first:][indices]
        pools[key] = dict(
            size=len(indices),
            overlap_original=int(np.sum(indices < 200)),
            mean_2013_median=round(float(np.median(x[:, :3].mean(axis=1))), 2),
            fitted_2015_median=round(float(np.median(x[:, 3])), 2),
            aperture_2015_median=round(float(np.median(aperture[1:][indices])), 2),
        )
    rows = []
    for j, (radius, order) in enumerate(GEOMETRIES):
        delta = val.changes(flux[j])[:, 1]
        target = delta[0]
        samples = {}
        for key, indices in groups.items():
            values = delta[first:][indices]
            med = float(np.median(values))
            sd = float(values.std(ddof=1))
            samples[key] = dict(
                median=round(med, 3),
                sd=round(sd, 3),
                mad_sigma=round(float(phot.robust(values)), 3),
                p95=round(float(np.percentile(values, 95)), 3),
                exceed=int((values >= target).sum()),
                scaled=round(float((target - med) / sd), 3),
            )
        rows.append(
            dict(radius=radius, order=order, observed=round(float(target), 3), samples=samples)
        )
    return dict(
        group=group,
        seed=17250 + group,
        rows=rows,
        pools=pools,
        max_svd_diff_nJy=error,
        aperture_2015_target=round(float(aperture[0]), 2),
        central_2013_target=round(float(np.mean(observed[:3])), 2),
        central_2015_target=round(float(observed[3]), 2),
    )
