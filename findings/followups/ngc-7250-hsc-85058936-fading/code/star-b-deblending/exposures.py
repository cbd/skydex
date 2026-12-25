"""Split-exposure control using native FLC CCDs, without drizzling."""

import hashlib
import io
import json
import math

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from photometry import (
    B,
    BASE,
    VISITS,
    Frame,
    Profile,
    affine,
    boxcar,
    design,
    geometry,
    norm,
    prepare,
    psf_indices,
    robust,
    rounded,
    scene_for,
    transform,
)
from validation import reference


def visit_inputs():
    result = {}
    for visit in VISITS:
        path = BASE / "headers" / ("head-" + visit + ".raw")
        with path.open("rb") as fp:
            hdr = fits.Header.fromfile(fp)
        products = list(
            dict.fromkeys(
                str(v).split("_flc.fits")[0]
                for k, v in hdr.items()
                if k.startswith("D0") and k.endswith("DATA") and "_flc.fits" in str(v)
            )
        )
        assert products, visit
        for name in products:
            assert name not in result
            result[name] = visit
    return result


def hdu_set(root, folder=BASE / "detheaders"):
    meta = json.loads((folder / (root + ".json")).read_text())
    raw = (folder / (root + ".hdr")).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == meta["sha256"]
    h = []
    for entry in meta["hdus"]:
        pos = entry["local"]
        header = fits.Header.fromfile(io.BytesIO(raw[pos : pos + entry["length"]]))
        assert header.get("EXTNAME", "PRIMARY") == entry["name"]
        h.append(header)
    return meta, h


def wcs_approx(h):
    # Only to locate the field. The auxiliary distortion maps are not being
    # transferred. Refine even these SIP-corrected coordinates with local stars.
    cut = h.copy()
    for k in list(cut):
        if k.startswith(("CPDIS", "D2IM", "DP1", "DP2", "DET2IM")):
            del cut[k]
    return WCS(cut)


def plan_chip(root, visit, radius=6.5):
    meta, hd = hdu_set(root)
    proposals = []
    for ext in (1, 4):
        sci, err, dq = hd[ext : ext + 3]
        assert [v["EXTNAME"] for v in (sci, err, dq)] == ["SCI", "ERR", "DQ"]
        assert [v["BITPIX"] for v in (sci, err, dq)] == [-32, -32, 16]
        assert all(v.get("BSCALE", 1) == 1 and v.get("BZERO", 0) == 0 for v in (sci, err, dq))
        assert all(
            v["NAXIS1"] == sci["NAXIS1"] and v["NAXIS2"] == sci["NAXIS2"] for v in (err, dq)
        )
        nx, ny = sci["NAXIS1"], sci["NAXIS2"]
        w = wcs_approx(sci)
        try:
            x, y = w.all_world2pix([B], 0)[0]
        except Exception:
            continue
        scale = 3600 * math.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))
        margin = min(x, y, nx - x - 1, ny - y - 1) * scale
        if margin < 0.6:
            continue
        size = int(np.ceil(radius / scale))
        cx, cy = int(round(x)), int(round(y))
        limits = [
            max(cx - size, 0),
            max(cy - size, 0),
            min(cx + size + 1, nx),
            min(cy + size + 1, ny),
        ]
        locations = {
            p.lower(): meta["hdus"][ext + i]["data"] for i, p in enumerate(("SCI", "ERR", "DQ"))
        }
        proposals.append(
            dict(
                visit=visit,
                chip=sci["CCDCHIP"],
                hdu=ext,
                shape=[nx, ny],
                box=limits,
                center=[round(float(x), 3), round(float(y), 3)],
                margin=round(float(margin), 3),
                scale=round(scale, 6),
                unit=sci.get("BUNIT"),
                exposure=hd[0]["EXPTIME"],
                url=meta["url"],
                etag=meta["etag"],
                sha=meta["sha256"],
                **locations,
            )
        )
    if len(proposals) != 1:
        raise ValueError(f"{root}: {len(proposals)} valid chips")
    return proposals[0]


def reference_catalog():
    frames, p = prepare()
    f = frames[0]
    ix = np.flatnonzero((norm(f.cat) < 13) & (norm(f.cat) > 1))
    result = dict(
        scene=rounded(scene_for("webb"), 8),
        reference=rounded(np.column_stack([f.cat[ix], f.stars[ix, 2:5]]), 6),
    )
    pts, vec, g = reference()
    use = norm(pts) < 12.5
    result.update(cal=rounded(np.column_stack((pts[use], (vec * g)[use])), 6))
    return result


class Chip(Frame):
    def __init__(self, root, refs):
        self.root = root
        meta, hd = hdu_set(root)
        folder = BASE / "chips"
        log = json.loads((folder / (root + ".json")).read_text())
        plan = log["plan"]
        self.visit = plan["visit"]
        h = hd[plan["hdu"]]
        assert meta["sha256"] == plan["sha"] and meta["etag"] == plan["etag"]
        assert meta["url"] == plan["url"] and h["BUNIT"].strip() == "ELECTRONS"
        self.exposure = plan["exposure"]
        self.chip = h["CCDCHIP"]
        x0, y0, x1, y1 = plan["box"]
        self.corner = np.array([x0, y0])

        def pixels(ext):
            path = folder / (root + "." + ext)
            data = path.read_bytes()
            assert hashlib.sha256(data).hexdigest() == log["files"][path.name]
            return np.frombuffer(data, dtype=">i2" if ext == "dq" else ">f4").reshape(
                y1 - y0, x1 - x0
            )

        self.dq = pixels("dq").astype("uint16")
        self.sci = pixels("sci").astype(float)
        self.err = pixels("err").astype(float)
        self.factor = (
            h.get("PHOTFLAM", hd[0].get("PHOTFLAM"))
            * h.get("PHOTPLAM", hd[0].get("PHOTPLAM")) ** 2
            * 1e32
            / 2.99792458e18
            / self.exposure
        )
        self.phot = 1.0
        self.good = (
            (self.dq == 0) & (self.err > 0) & np.isfinite(self.sci) & np.isfinite(self.err)
        )
        self.w = self.good.astype(float)
        self.weight = 1.0
        self.raw = self.sci * self.factor
        self.sky = np.median(self.raw[self.good])
        self.img = np.where(self.good, self.raw - self.sky, 0.0)
        self.sigma = robust((self.img - boxcar(self.img, 2))[self.good])
        self.wcs = wcs_approx(h)
        self.anchor = np.array([3600 * np.cos(np.deg2rad(B[1])), 3600])
        self.scale = plan["scale"]
        self.stars = self.find(detector=True)
        self.cat = (self.wcs.all_pix2world(self.stars[:, :2] + self.corner, 0) - B) * self.anchor
        self.mapping = np.array([[1.0, 0.0], [0.0, 1.0], [0.0, 0.0]])
        self.trans = self.jacobian()
        self.orig = self.trans.copy()
        self.match(refs)
        self.trans = self.jacobian()
        self.scale = 1.0 / np.sqrt(abs(np.linalg.det(self.trans[:2])))
        self.cat = (self.cat - self.mapping[2]) @ np.linalg.inv(self.mapping[:2])

    def pixel(self, xy):
        xy = np.asarray(xy)
        sky = B + transform(xy, self.mapping) / self.anchor
        return self.wcs.all_world2pix(sky.reshape(-1, 2), 0).reshape(xy.shape) - self.corner

    def jacobian(self):
        sky = np.array([[0.0, 0.0], [0.1, 0.0], [0.0, 0.1]])
        return affine(sky, self.pixel(sky))

    def match(self, refs):
        first = refs[:, :2]
        ix = np.flatnonzero(
            (norm(self.cat) > 0.8) & (self.stars[:, 3] < 0.39) & (self.stars[:, 4] > 0.5)
        )
        delta = self.cat[ix][None, :] - first[:, None]
        close = delta[norm(delta) < 0.9]
        if not len(close):
            raise ValueError(f"no potential matches, detections={len(self.cat)}")
        bins = np.arange(-0.925, 0.926, 0.05)
        count, _, _ = np.histogram2d(*close.T, bins=(bins, bins))
        ij = np.unravel_index(count.argmax(), count.shape)
        shift = bins[list(ij)] + 0.025
        for size in (0.08, 0.05, 0.04):
            d = close[norm(close - shift) < size]
            shift = np.median(d, axis=0)
        distances = norm(delta - shift)
        nearest = distances.argmin(axis=1)
        indices = np.arange(len(first))
        ok = (distances[indices, nearest] < 0.055) & (
            distances.argmin(axis=0)[nearest] == indices
        )
        i, j = indices[ok], ix[nearest[ok]]
        if len(i) < 12 or norm(shift) > 0.80:
            raise ValueError(
                f"shift={shift} matched={len(i)} detections={len(self.cat)} good={self.good.mean():.3f}"
            )
        hold = np.arange(len(i)) % 4 == 0
        use = ~hold
        for _ in range(5):
            if use.sum() < 8:
                raise ValueError("insufficient inliers")
            self.mapping = affine(first[i[use]], self.cat[j[use]])
            off = self.cat[j] - transform(first[i], self.mapping)
            use = ~hold & (norm(off) < max(0.015, 3.5 * robust(off)))
        self.matches = j
        self.registration = [
            int(use.sum()),
            int(hold.sum()),
            *rounded(shift * 1000, 2),
            *rounded(np.percentile(norm(off[hold]) * 1000, [50, 90]), 2),
        ]
        if self.registration[4] > 25.0:
            raise ValueError(f"registration {self.registration}")
        # Artifacts in individual CCDs can mimic stars. Retain only sources
        # matched to the deep mosaic, still excluding the target vicinity.
        self.stars = self.stars[j]
        self.cat = self.cat[j]


def basic(f, scene):
    ctr = f.pixel(scene[0])
    x, y = np.rint(ctr).astype(int)
    yy, xx = np.mgrid[y - 8 : y + 9, x - 8 : x + 9]
    dr = np.hypot(xx - ctr[0], yy - ctr[1]) * f.scale
    core = f.dq[yy, xx][dr < 0.080]
    count = f.dq[yy, xx][dr < 0.22]
    return dict(
        visit=f.visit,
        chip=f.chip,
        exposure=f.exposure,
        center=rounded(ctr + f.corner, 2),
        good=round(float(f.good.mean()), 3),
        reg=f.registration,
        psf=len(psf_indices(f)),
        factor=round(float(f.factor), 4),
        noise=round(float(f.sigma), 3),
        bad_core=int(np.sum(core != 0)),
        core_bits=int(np.bitwise_or.reduce(core)),
        bad_fit=int(np.sum(count != 0)),
        pixfit=len(count),
    )


def fit_one(f, scene, calib, radius=0.22, pool=()):
    out = basic(f, scene)
    profile = Profile(f, pool=pool)
    centers = calib[:, :2]
    pixels = f.pixel(centers)
    edge = np.min(np.minimum(pixels, np.array(f.img.shape[::-1]) - 1 - pixels), axis=1) * f.scale
    take = (edge > 0.46) & (calib[:, 2:5].mean(axis=1) > 300.0)
    xy = np.vstack(([[0.0, 0.0]], centers[take]))
    delta, z, valid, _ = geometry(f, xy, radius)
    ij = (delta + f.pixel(xy)[:, None, :]).round().astype(int)
    err = f.err[ij[:, :, 1], ij[:, :, 0]] * f.factor
    m = design(f, profile, delta, scene, 1)
    n = np.sum(valid, axis=1)
    # Remove isolated large positive residuals, record all masks near B.
    mask = valid.copy()
    for _ in range(3):
        op = np.linalg.pinv(m * mask[:, :, None])
        pars = (op @ z[:, :, None])[:, :, 0]
        resid = z - (m @ pars[:, :, None])[:, :, 0]
        clean = valid & (resid <= 6.0 * np.maximum(err, f.sigma))
        if np.array_equal(mask, clean):
            break
        mask = clean
    op = np.linalg.pinv(m * mask[:, :, None])
    pars = (op @ z[:, :, None])[:, :, 0]
    resid = z - (m @ pars[:, :, None])[:, :, 0]
    core = norm(delta - scene[0] @ f.trans[:2]) * f.scale < 0.08
    dropped = valid & ~mask
    hascore = np.all(~core | mask, axis=1)
    use = hascore[1:] & (mask[1:].sum(axis=1) > 0.85 * np.median(n))
    ref = calib[take, 2:5].mean(axis=1)
    ratios = pars[1:, 0][use] / ref[use]
    star_ids = np.flatnonzero(take)[use]
    err0 = norm(op[0, 0] * err[0])
    resids = (resid[0] / np.maximum(err[0], 0.01))[mask[0]]
    out.update(
        profiles=len(profile.ix),
        exposure_references=len(ratios),
        ratios=dict(zip(star_ids, ratios)),
        raw=pars[0, :3],
        stat=err0,
        maxres=round(float(np.max(np.abs(resids))), 2),
        clipped=int(dropped[0].sum()),
        clipped_core=int(np.sum(dropped[0] & core[0])),
        usable=bool(hascore[0] and mask[0].sum() > 0.85 * out["pixfit"]),
    )
    return out


def calibrate_visit(rows):
    # Group by star first so a reference with more usable exposures does not
    # outweigh its neighbors. One multiplicative gain per F814W visit.
    by_star = {}
    for row in rows:
        for star, r in row.pop("ratios").items():
            by_star.setdefault(star, []).append(r)
    ratios = np.array([np.median(v) for v in by_star.values()])
    gain = 1.0 / np.median(ratios) if len(ratios) else 1.0
    for row in rows:
        row.update(
            ncal=len(ratios),
            gain=round(float(gain), 4),
            frac_sd=round(float(robust(ratios * gain)), 3) if len(ratios) else None,
            flux=rounded(row.pop("raw") * gain, 2),
            staterr=round(float(row.pop("stat") * gain), 2),
            usable=bool(row["usable"] and len(ratios) >= 8 and 0.5 < gain < 1.8),
        )


def report(ref):
    """Fit every input. Missing chips must stop the check, not disappear from a count."""
    cat, scene, cal = (np.array(ref[key]) for key in ("reference", "scene", "cal"))
    chips = {root: Chip(root, cat) for root in visit_inputs()}
    data = {}
    for root, f in chips.items():
        pool = [
            g
            for g in chips.values()
            if g.chip == f.chip and (g.visit == f.visit or g.root[0] == f.root[0] == "i")
        ]
        data[root] = fit_one(f, scene, cal, pool=pool)
    for visit in VISITS:
        group = [v for v in data.values() if v["visit"] == visit]
        calibrate_visit(group)
    epochs = {}
    for visit in VISITS:
        entries = [row for row in data.values() if row.get("visit") == visit and row["usable"]]
        x = [row["flux"][0] for row in entries]
        if not x:
            continue
        epochs[visit] = dict(
            n=len(x),
            values=x,
            mean=round(float(np.mean(x)), 2),
            median=round(float(np.median(x)), 2),
        )
    return dict(data=data, epochs=epochs)
