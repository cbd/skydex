"""Independent WCS, detector flags and profile checks on FLC pixels without resampling."""

import hashlib
import json

import numpy as np

import archive
import photometry as p
import exposures as e

POS = (334.572660, 40.563863)
ORIGIN = np.array([0.016, -0.006])
ONE = np.zeros((1, 2))


def bundle(folder):
    p.POINTS["B"] = e.B = POS
    e.BASE = folder
    archive.TRANSFERS.clear()
    archive.visit(p.VISITS[0], "B", True)
    assert not archive.TRANSFERS
    for visit in p.VISITS:
        h = p.BASE / "headers" / ("head-" + visit + ".raw")
        plan = archive.MANIFEST["stamps"][visit]["plan"]
        assert hashlib.sha256(h.read_bytes()).hexdigest() == plan["sha"]
    names = {}
    for root, v in inputs().items():
        stored = json.loads((folder / "chips" / (root + ".json")).read_text())
        assert e.plan_chip(root, v) == stored["plan"], root
        assert stored["plan"]["unit"] == "ELECTRONS" and stored["plan"]["margin"] > 1.0
        names[root] = v
    assert len(names) == 26
    return names


def inputs():
    expected = {}
    from astropy.io import fits

    for visit in p.VISITS:
        file = p.BASE / "headers" / ("head-" + visit + ".raw")
        with file.open("rb") as stream:
            primary = fits.Header.fromfile(stream)
        rows = [
            q.split("_flc.fits")[0]
            for k, q in primary.items()
            if k.startswith("D0")
            and k.endswith("DATA")
            and isinstance(q, str)
            and "_flc.fits" in q
        ]
        for name in dict.fromkeys(rows):
            assert name not in expected
            expected[name] = visit
    return expected


def sources(first):
    chosen = (p.norm(first.cat) > 1.0) & (p.norm(first.cat) < 13.0)
    coords = first.cat[chosen]
    model = p.Profile(first)
    pix = first.pixel(coords)
    margin = (
        np.min(np.minimum(pix, np.array(first.img.shape[::-1]) - 1 - pix), axis=1)
        * first.scale
    )
    coords = coords[margin > 0.75]
    fitted = p.fit_batch(first, model, coords, ONE)[0][:, 0]
    flux = np.array([first.aperture(q) for q in coords])
    # Use only the reference centre and reference exposure for selection.
    valid = (fitted > 300) & (fitted < 5000) & (flux > 250) & (flux < 6000)
    assert valid.sum() >= 30
    return np.column_stack((coords[valid], fitted[valid], flux[valid]))


def inspect(f):
    info = e.basic(f, ORIGIN[None, :])
    xy = f.pixel(ORIGIN)
    info["available"] = float(
        np.minimum(xy, np.array(f.img.shape[::-1]) - 1 - xy).min() * f.scale
    )
    assert info["available"] > 0.7
    info["exposure"] = f.exposure
    info["dq_good"] = int((f.dq == 0).sum())
    info["training_n"] = len(p.psf_indices(f))
    info["chip"] = int(f.chip)
    return info


def profiles(chips, root):
    f = chips[root]
    match = lambda g: g.chip == f.chip and g.visit == f.visit
    pool = [g for g in chips.values() if match(g) and len(p.psf_indices(g))]
    if not len(p.psf_indices(f)):
        if not pool:
            raise ValueError("no eligible training star in visit " + f.visit)
        anchor = pool[0]
    else:
        anchor = f
    main = p.Profile(anchor, pool=pool)
    assert len(main.ix) >= 8
    return main, len(pool)


def amplitudes(f, model, points, radius=0.22, degree=1):
    d, z, ok, w = p.geometry(f, points, radius)
    r = p.norm(d) * f.scale
    region = r <= radius
    core = r < 0.08
    xy = np.rint(d + f.pixel(points)[:, None, :]).astype(int)
    err = f.err[xy[:, :, 1], xy[:, :, 0]] * f.factor
    m = p.design(f, model, d, ONE, degree)
    mask = ok.copy()
    raw = None
    # The outer mask changes only on a large positive residual. Both the
    # untrimmed fit and the flag counts are reported along with the default.
    for _ in range(4):
        op = np.linalg.pinv(m * mask[:, :, None])
        pars = (op @ z[:, :, None])[:, :, 0]
        residual = z - (m @ pars[:, :, None])[:, :, 0]
        if raw is None:
            raw = pars[:, 0].copy()
        improved = mask & (residual <= 6.0 * np.maximum(err, f.sigma))
        if np.array_equal(mask, improved) or _ == 3:
            break
        mask = improved
    good = (~core | mask).all(axis=1) & (mask.sum(axis=1) >= 0.75 * region.sum(axis=1))
    dropped = ok & ~mask
    stat = p.norm(op[:, 0, :] * np.where(mask, err, 0.0))
    return (
        pars[:, 0],
        good,
        stat,
        dict(
            pre=raw,
            core_bad=(core & ~ok).sum(axis=1),
            clipped=dropped.sum(axis=1),
            clipped_core=(dropped & core).sum(axis=1),
            n=mask.sum(axis=1),
            total=region.sum(axis=1),
        ),
    )


def measure(chips, root, refs):
    f = chips[root]
    info = inspect(f)
    model, pool = profiles(chips, root)
    pix = f.pixel(refs[:, :2])
    margin = (
        np.min(np.minimum(pix, np.array(f.img.shape[::-1]) - 1 - pix), axis=1) * f.scale
    )
    keep = margin > 0.8
    selected = refs[keep]
    points = np.vstack((ORIGIN, selected[:, :2]))
    val, ok, err, flags = amplitudes(f, model, points)
    index = np.flatnonzero(ok[1:])
    ratio = val[1:][index] / selected[index, 2]
    assert np.isfinite(ratio).all() and np.isfinite(val[0])
    ids = np.flatnonzero(keep)[index]
    info.update(
        n_cal=len(index),
        ratio={int(i): float(x) for i, x in zip(ids, ratio, strict=True)},
        psf_rows=len(model.ix),
        pool=pool,
        native=float(val[0]),
        formal=float(err[0]),
        clean=bool(ok[0]),
        before=float(flags["pre"][0]),
        **{k: int(x[0]) for k, x in flags.items() if k != "pre"},
    )
    info["near"] = dict()
    for r, k in ((0.16, 1), (0.28, 1), (0.22, 0), (0.22, 2)):
        a, q, _, _ = amplitudes(f, model, ORIGIN[None, :], r, k)
        info["near"][f"{r:.2f}_{k}"] = float(a[0]) if q[0] else None
    return info


def calibrate(values):
    by_star = {}
    for v in values:
        for i, q in v.pop("ratio").items():
            by_star.setdefault(i, []).append(q)
    arr = np.array([np.median(by_star[j]) for j in sorted(by_star)])
    assert len(arr) >= 8, len(arr)
    gain = 1 / np.median(arr)
    assert 0.5 < gain < 1.8, gain
    folds = [1 / np.median(arr[g::2]) for g in (0, 1)]
    confirm = [
        dict(
            n=len(arr[1 - g :: 2]),
            cross=float(np.median(arr[1 - g :: 2]) * a),
            spread=float(p.robust(arr[1 - g :: 2] * a)),
        )
        for g, a in enumerate(folds)
    ]
    for v in values:
        v.update(
            calibrated=float(v["native"] * gain),
            untrimmed=float(v["before"] * gain),
            statistical=float(v["formal"] * gain),
            gain=float(gain),
            swap=[float(a * v["native"]) for a in folds],
        )
    selected = [v["calibrated"] for v in values if v["clean"]]
    return dict(
        total=len(values),
        accepted=len(selected),
        gain=float(gain),
        n_stars=len(arr),
        scatter=float(p.robust(arr * gain)),
        halves=confirm,
        positive=int(np.sum(np.array(selected) > 0)),
        mean=float(np.mean(selected)) if selected else None,
        median=float(np.median(selected)) if selected else None,
    )


def run(task, folder):
    names = bundle(folder)
    first = p.Frame(p.VISITS[0])
    first.align(first)
    refs = first.cat[(p.norm(first.cat) > 1.0) & (p.norm(first.cat) < 13.0)]
    cal = sources(first)
    chips = {}
    rejected = {}
    for name in names:
        try:
            chips[name] = e.Chip(name, refs)
        except ValueError as exc:
            rejected[name] = str(exc)
    basic = {root: inspect(f) for root, f in chips.items()}
    info = dict(
        reference=len(refs),
        calibrators=len(cal),
        frames=basic,
        rejected=rejected,
        expected=len(names),
    )
    if task == "summary":
        return info
    if task == "indices":
        return dict(calibrators=cal.tolist(), rejected=rejected)
    details = {}
    for root in chips:
        try:
            details[root] = measure(chips, root, cal)
        except ValueError as exc:
            rejected[root] = str(exc)
    info["visits"] = {}
    for visit in p.VISITS:
        series = [v for v in details.values() if v["visit"] == visit]
        if series:
            info["visits"][visit] = calibrate(series)
    info["frames"] = details
    assert set(details).isdisjoint(rejected) and set(details) | set(rejected) == set(
        names
    )
    return info
