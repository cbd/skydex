"""Make registered display samples and native-pixel radial summaries for the figure."""

import numpy as np
import photometry as p
import scene
import contrast

CENTER = contrast.ORIGIN


def stamp(f, b):
    step = 0.016
    y, x = np.mgrid[-50:51, -50:51] * step
    xy = np.stack((-x, -y), axis=2) + CENTER
    pos = f.pixel(xy)
    valid = p.interp(f.good.astype(float), pos) > 0.9999
    assert valid[np.hypot(x, y) < 0.20].all()
    q = (p.interp(f.img, pos) * f.phot - b["rings"][2]["sky"]) * (0.04 / f.scale) ** 2
    assert np.isfinite(q).all()
    return q, valid


def radial(f, model, b):
    # Fix pixels on the native arrays. Display resampling never enters the fit.
    d, z, ok, _ = p.geometry(f, [CENTER], 0.65)
    a = p.design(f, model, d, scene.SINGLE, 1)[0]
    d, z, ok = d[0], z[0], ok[0]
    r = p.norm(d) * f.scale
    use = (r <= 0.22) & ok
    coeff = np.linalg.pinv(a[use]) @ z[use]
    assert abs(coeff[0] - b["fit"]) < 1e-4
    plane = a[:, 1:] @ coeff[1:]
    columns = []
    for i in range(15):
        select = (r >= 0.04 * i) & (r < 0.04 * (i + 1)) & ok
        assert select.any()
        factor = (0.04 / f.scale) ** 2
        columns.append(
            [
                float(select.sum()),
                float(np.mean(z[select] - b["rings"][2]["sky"]) * factor),
                float(np.mean(z[select] - plane[select]) * factor),
                float(np.mean(a[select, 0]) * coeff[0] * factor),
                float(np.median(z[select] - b["rings"][2]["sky"]) * factor),
            ]
        )
    return columns


def make():
    frames, profs = contrast.suite()
    balance = contrast.diagnostics()
    pairs = [stamp(f, b) for f, b in zip(frames, balance["visits"], strict=True)]
    images = np.stack([a for a, _ in pairs])
    valid = np.stack([flag for _, flag in pairs])
    bins = np.array(
        [
            radial(f, m, b)
            for f, m, b in zip(frames, profs, balance["visits"], strict=True)
        ]
    )
    hits = np.array([valid[sl].sum(axis=0) for sl in contrast.GROUPS.values()])
    total = np.array(
        [(images[sl] * valid[sl]).sum(axis=0) for sl in contrast.GROUPS.values()]
    )
    panels = total / np.maximum(1, hits)
    display = dict(
        order=list(contrast.GROUPS),
        box=1.616,
        step=0.016,
        wcs="North up, east left",
        stretch=[-12, 40],
        units="nJy per 0.04 arcsec square, relative to each annulus",
        omitted=(~valid).sum(axis=(1, 2)).tolist(),
        holes=(hits == 0).sum(axis=(1, 2)).tolist(),
        centers=panels[:, 50, 50].tolist(),
        limits=np.percentile(panels, [0, 2, 50, 95, 98, 100], axis=(1, 2)).T.tolist(),
        radial=bins[4:].mean(axis=0).tolist(),
    )
    return display, dict(panels=panels, hits=hits, bins=bins)
