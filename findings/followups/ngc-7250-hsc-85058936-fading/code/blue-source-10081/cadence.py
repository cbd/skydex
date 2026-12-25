"""Within-orientation slopes for the same 2013 field position on 11 dates."""

import json

import numpy as np
import archive
import contrast
import photometry as p
import scene
import validation as v

FIX = contrast.ORIGIN
ROOTS = tuple(
    f"ic13{k}010"
    for k in ("94", "95", "96", "97", "98", "99", "0a", "0b", "0c", "0d", "0e")
)
RAD = (0.16, 0.22, 0.28)


def setup(base):
    prior = scene.prior()
    values = [r for r in prior["lightcurves"] if r["filter"] == "F350LP"]
    assert len(values) == len(ROOTS) and [v["visit"] + "010" for v in values] == list(
        ROOTS
    )
    p.POINTS["B"] = scene.POS
    archive.TRANSFERS.clear()
    archive.visit(p.VISITS[0], "B", True)
    assert not archive.TRANSFERS
    ref = p.Frame(p.VISITS[0])
    frames = []
    inputs = []
    for root, entry in zip(ROOTS, values, strict=True):
        f = p.Frame(root, "B", base)
        m = json.loads((base / "stamps" / (root + ".json")).read_bytes())["plan"]
        assert (
            f.filter == "F350LP"
            and f.date == m["date"]
            and abs(float(entry["mjd"]) - m["mjd"]) < 0.0051
        )
        assert abs(f.h["ORIENTAT"] - m["orient"]) < 1e-7
        f.align(ref)
        assert (
            f.registration[0] >= 7
            and f.registration[2] >= 2
            and f.registration[-2] < 50.0
        )
        assert p.norm(ref.cat[f.standards[0]]).min() > 0.9
        assert f.phot == 1.0 and f.factor > 0
        d = scene.field(f, FIX)
        assert d["margin"] > 1.0 and d["inner_missing"] == 0
        frames.append(f)
        inputs.append(
            dict(
                root=root,
                date=f.date,
                mjd=m["mjd"],
                angle=m["orient"],
                registration=f.registration,
                seconds=f.exposure,
                scale=f.scale,
                factor=f.factor,
                margin=d["margin"],
                published=float(entry["flux_nJy"]),
                published_error=float(entry["sky_err_nJy"]),
            )
        )
    x = np.array([r["mjd"] for r in inputs])
    theta = np.array([r["angle"] for r in inputs])
    jumps = np.abs((np.diff(theta) + 180) % 360 - 180) > 5
    groups = np.cumsum(np.r_[0, jumps]).astype(int)
    assert np.all(np.diff(x) > 0)
    for j, r in zip(groups, inputs, strict=True):
        r["group"] = int(j)
    return frames, inputs, x, groups


def gains(raw):
    med = np.median(raw, axis=1, keepdims=True)
    ratios = med / raw
    full = np.median(ratios, axis=0)
    split = np.stack([np.median(ratios[k::2], axis=0) for k in range(2)])
    held = np.where((np.arange(len(raw)) % 2 == 0)[:, None], split[1], split[0])
    assert np.max(np.abs(split - 1)) < 0.4 and np.max(np.abs(full - 1)) < 0.4
    return full, split, held


def stars(frames):
    initial = frames[0].cat
    xy = v.valid_centers(frames, initial[p.norm(initial) > 1.0])
    raw = np.array([[f.aperture(t) for f in frames] for t in xy])
    mid = np.median(raw, axis=1)
    ok = (mid > 250) & (mid < 5000) & (raw > 0).all(axis=1)
    chosen = np.flatnonzero(ok)
    chosen = chosen[np.argsort(xy[chosen, 0])]
    assert len(chosen) >= 12
    return xy[chosen], raw[chosen]


def slopes(x, g):
    labels = np.unique(g)
    assert all(np.count_nonzero(g == i) >= 3 for i in labels), g
    x = x - x.mean()
    d = np.column_stack([g == i for i in labels]).astype(float)
    a = np.column_stack([np.ones(len(x)), x])
    together = np.column_stack([d, x])
    single = np.column_stack([d, d * x[:, None]])
    assert np.linalg.matrix_rank(single) == single.shape[1]
    w = np.vstack(
        (
            np.linalg.pinv(a)[-1],
            np.linalg.pinv(together)[-1],
            np.linalg.pinv(single)[-len(labels) :],
        )
    )
    ops = {"single": a, "step": d, "within": together, "separate": single}
    assert np.max(np.abs(w @ x - 1.0)) < 1e-8
    assert np.max(np.abs(w[1:] @ d)) < 1e-8
    return ops, w


def detail(y, ops):
    y = np.asarray(y)
    out = {}
    for case, a in ops.items():
        coef = np.linalg.lstsq(a, y, rcond=None)[0]
        resid = y - a @ coef
        hat = np.diag(a @ np.linalg.pinv(a))
        assert np.max(hat) < 0.99999
        error = resid / (1.0 - hat)
        record = dict(
            coef=coef.tolist(),
            rmse=float(np.sqrt(np.mean(resid**2))),
            prediction_rmse=float(np.sqrt(np.mean(error**2))),
            omitted=error.tolist(),
        )
        if case == "within":
            leave = []
            for j in range(len(y)):
                keep = np.arange(len(y)) != j
                fit = np.linalg.lstsq(a[keep], y[keep], rcond=None)[0]
                assert abs(error[j] - (y[j] - a[j] @ fit)) < 1.0e-5
                leave.append(float(fit[-1]))
            record["leave_slope"] = leave
        out[case] = record
    return out


def field_summary(y, z, w, ix):
    goal = w @ y
    b = z[ix] @ w.T
    assert np.isfinite(b).all()
    return dict(
        n=len(ix),
        target=goal.tolist(),
        mid=np.median(b, axis=0).tolist(),
        scatter=p.robust(b, axis=0).tolist(),
        lower=(b <= goal).sum(axis=0).tolist(),
        joint=int(np.all(b[:, 2:] <= goal[None, 2:], axis=1).sum()),
        interval=np.percentile(b, [2.5, 97.5], axis=0).T.tolist(),
    )


def measure(base):
    frames, inputs, x, g = setup(base)
    models = [p.Profile(f) for f in frames]
    assert all(
        p.norm(f.cat[m.ix]).min() > 1 for f, m in zip(frames, models, strict=True)
    )
    ops, w = slopes(x, g)
    centers, starap = stars(frames)
    full, split, held = gains(starap)
    xy = np.vstack((FIX, centers))
    weights = np.vstack((full, held))
    features = []
    fit = []
    trials = []
    for i, (f, m) in enumerate(zip(frames, models, strict=True)):
        vals = np.concatenate(
            [contrast.feature_set(f, xy[j : j + 48]) for j in range(0, len(xy), 48)]
        )
        assert np.isfinite(vals).all()
        assert np.allclose(vals[1:, -1], starap[:, i], atol=0.002)
        assert abs(vals[0, -1] - f.aperture(FIX)) < 0.002
        features.append(vals)
        result = p.fit_batch(f, m, xy, scene.SINGLE)[0][:, 0]
        fit.append(result)
        inputs[i].update(
            profile_stars=len(m.ix),
            raw_fit=float(result[0]),
            raw_aperture=float(vals[0, -1]),
            gain=float(full[i]),
            gain_halves=split[:, i].tolist(),
            fit=float(result[0] * full[i]),
            aperture=float(vals[0, -1] * full[i]),
            census=float(f.aperture(np.zeros(2))),
            census_gain=float(f.aperture(np.zeros(2)) * full[i]),
        )
        trials.append(
            [
                scene.estimate(f, m, FIX, r, q)["amplitude"]
                for r in RAD
                for q in (0, 1, 2)
            ]
        )
    grid = np.array(features).transpose(1, 0, 2)
    raw_fit = np.column_stack(fit)
    calibrated = {"fit": raw_fit * weights, "aperture": grid[:, :, -1] * weights}
    # The comparison-star selection uses brightness and the outer sky only.
    # The field stars' own slopes play no role in choosing them.
    med_ap = np.median(calibrated["aperture"], axis=1)
    assert np.all(med_ap > 0)
    features = np.column_stack((np.log(med_ap), np.median(grid[:, :, :3], axis=1)))
    width = np.maximum(p.robust(features[1:], axis=0), [0.15, 1.0, 0.10, 0.5])
    distance = np.sum(((features[1:] - features[0]) / width) ** 2, axis=1)
    near = 1 + np.argsort(distance)[:50]
    selected = {"field": np.arange(1, len(xy)), "matched": near}
    results = {}
    data = dict(
        position=xy,
        gain=weights,
        raw=raw_fit,
        field=grid,
        near=near,
        angles=g,
        epochs=x,
        gain_halves=split,
        score=distance,
        operators=w,
        settings=np.array(trials) * full[:, None],
    )
    for case, arr in calibrated.items():
        assert np.isfinite(arr).all()
        stats = {"models": detail(arr[0], ops), "daily": (w @ arr[0]).tolist()}
        for k, ix in selected.items():
            stats[k] = field_summary(arr[0], arr, w, ix)
            # Normalize each method by its own time median. Keep nonpositive
            # profiles in absolute comparisons, skip unstable denominators here.
            mid = np.median(arr, axis=1)
            valid = ix[mid[ix] > 100]
            if len(valid):
                relative = arr / np.maximum(mid[:, None], 1.0)
                stats[k + "_fraction"] = field_summary(relative[0], relative, w, valid)
        raw = arr[0] / full
        stats["raw_daily"] = (w @ raw).tolist()
        stats["split_daily"] = ((raw * split) @ w.T).tolist()
        stats["fold_median"] = np.median(arr[1:] / med_ap[1:, None], axis=0).tolist()
        data[case] = arr
        results[case] = stats
    published = np.array([r["published"] for r in inputs])
    census = np.array([r["census"] for r in inputs])
    assert np.isfinite(census).all()
    tests = dict(
        published_slope=(w @ published).tolist(),
        raw_census_slope=(w @ census).tolist(),
        calibrated_census_slope=(w @ (census * full)).tolist(),
        rms_diff=float(np.sqrt(np.mean((census - published) ** 2))),
        corr=float(np.corrcoef(census, published)[0, 1]),
        variants={
            f"{r:.2f}_{q}": (w @ data["settings"][:, 3 * j + q]).tolist()
            for j, r in enumerate(RAD)
            for q in (0, 1, 2)
        },
    )
    assert np.allclose(tests["variants"]["0.22_1"], results["fit"]["daily"])
    for k, a in data.items():
        assert np.isfinite(a).all(), k
    return (
        dict(
            visits=inputs,
            n_stars=len(centers),
            span=float(np.ptp(x)),
            orientation_groups=np.bincount(g).tolist(),
            results=results,
            checks=tests,
        ),
        data,
    )
