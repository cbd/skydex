"""Native-pixel HST photometry, Webb reference positions and matched differences.

All image indices are zero based. Tangent-plane offsets are arcseconds east and
north of the published position in the first HST visit. Profile fluxes are in
nJy on a 0.12 arcsec aperture scale. No encircled-energy correction is applied.
"""

from functools import lru_cache
import hashlib
import io
import json
import math
import os
from pathlib import Path
import warnings

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning

warnings.filterwarnings("ignore", category=FITSFixedWarning)
BASE = Path(os.environ.get("SKYDEX_DATA", Path.cwd() / "ngc7250-cache"))
B = (334.573752, 40.567317)
TARGET = (334.583555, 40.546721)
CENSUS = (334.573206, 40.565590)
VISITS = (
    "ic1395020",
    "ic1399020",
    "ic130d020",
    "icuq03010",
    "jeyr23010",
    "jeyr24010",
    "jeyr25010",
    "jeyr26010",
)

WEBB = ("jw115",)


def header_info(raw, meta):
    assert hashlib.sha256(raw).hexdigest() == meta["sha256"]
    f = io.BytesIO(raw)
    primary = fits.Header.fromfile(f)
    assert primary["NAXIS"] == 0
    sci = fits.Header.fromfile(f)
    assert sci["EXTNAME"] == "SCI" and sci["BITPIX"] == -32
    assert sci.get("BZERO", 0) == 0 and sci.get("BSCALE", 1) == 1
    offset = f.tell()
    return primary, sci, offset


def regions(primary, sci, offset, root):
    wcs = WCS(sci)
    scale = 3600 * math.sqrt(abs(np.linalg.det(wcs.pixel_scale_matrix)))
    width, height = sci["NAXIS1"], sci["NAXIS2"]
    new = {
        "sci": offset,
        "nx": width,
        "ny": height,
        "weight_header": offset + math.ceil(width * height * 4 / 2880) * 2880,
        "scale": round(scale, 6),
        "exposure": primary.get("EXPTIME"),
        "unit": sci.get("BUNIT"),
        "filter": primary.get("FILTER", primary.get("FILTER2")),
        "date": primary.get("DATE-OBS"),
        "boxes": {},
    }
    for field, point, radius in (("B", CENSUS, 11.2), ("H", TARGET, 11.2)):
        if root in WEBB:
            if field != "B":
                continue
            point, radius = B, 7.7
        x, y = [int(round(float(k))) for k in wcs.world_to_pixel_values(*point)]
        half = int(round(radius / scale))
        x0, y0 = max(x - half, 0), max(y - half, 0)
        x1, y1 = min(x + half + 1, width), min(y + half + 1, height)
        if x0 < x1 and y0 < y1:
            new["boxes"][field] = [x0, y0, x1, y1]
    return new


POINTS = {"B": B, "H": TARGET}
DEG = np.pi / 180.0


def norm(x, axis=-1):
    return np.sqrt(np.sum(np.square(x), axis=axis))


def robust(x, axis=None):
    m = np.nanmedian(x, axis=axis, keepdims=True)
    return 1.4826 * np.nanmedian(np.abs(x - m), axis=axis)


def transform(xy, matrix):
    return np.asarray(xy) @ matrix[:2] + matrix[2]


def affine(x, y):
    a = np.column_stack((x, np.ones(len(x))))
    return np.linalg.lstsq(a, y, rcond=None)[0]


def boxcar(z, half=5):
    k = half * 2 + 1
    v = np.pad(z, half, mode="reflect")
    w = np.pad(v.cumsum(0).cumsum(1), ((1, 0), (1, 0)))
    return (w[k:, k:] - w[k:, :-k] - w[:-k, k:] + w[:-k, :-k]) / k**2


def disk(dx, dy, radius, sub=5):
    # Fractional-pixel circular aperture
    r = np.hypot(dx, dy)
    mask = (r < radius).astype(float)
    edge = np.abs(r - radius) < 0.71
    d = (np.arange(sub) + 0.5) / sub - 0.5
    x = dx[edge, None, None] + d[:, None]
    y = dy[edge, None, None] + d[None, :]
    mask[edge] = np.mean(x * x + y * y <= radius**2, axis=(1, 2))
    return mask


class Frame:
    def __init__(self, root, field="B", base=BASE):
        self.root, self.field = root, field
        folder = base / "stamps"
        hdr = base / "headers" / ("head-" + root + ".raw")
        meta = json.loads((folder / (root + ".json")).read_text())
        plan = meta["plan"]
        primary, h, offset = header_info(
            hdr.read_bytes(), json.loads(hdr.with_suffix(".json").read_text())
        )
        assert hashlib.sha256(hdr.read_bytes()).hexdigest() == plan["sha"]
        assert offset == plan["sci"]
        self.filter = plan["filter"]
        self.date = plan["date"]
        self.scale = plan["scale"]
        self.exposure = plan["exposure"]
        self.h = h
        x0, y0, x1, y1 = plan["boxes"][field]

        def data(ext):
            path = folder / (root + "." + field + "." + ext)
            raw = path.read_bytes()
            assert hashlib.sha256(raw).hexdigest() == meta["files"][path.name]
            return np.frombuffer(raw, dtype=">f4").reshape(y1 - y0, x1 - x0).astype(float)

        if root in WEBB:
            error = data("err")
            self.w = np.divide(
                1.0, error**2, out=np.zeros_like(error), where=(error > 0) & np.isfinite(error)
            )
        else:
            self.w = data("wht")
        self.weight = np.median(self.w[self.w > 0])
        fluxcal = h.get("PHOTFLAM", primary.get("PHOTFLAM"))
        pivot = h.get("PHOTPLAM", primary.get("PHOTPLAM"))
        if root in WEBB:
            assert plan["unit"].lower() == "mjy/sr"
            self.factor = float(h.get("PIXAR_SR", primary.get("PIXAR_SR"))) * 1.0e15
        else:
            assert plan["unit"] == "ELECTRONS/S", plan["unit"]
            self.factor = float(fluxcal) * float(pivot) ** 2 * (1e32 / 2.99792458e18)
        self.raw = data("sci") * self.factor
        self.good = np.isfinite(self.raw) & (self.w > (0 if root in WEBB else 0.25 * self.weight))
        self.sky = np.median(self.raw[self.good])
        self.img = np.where(self.good, self.raw - self.sky, 0)
        self.sigma = robust((self.img - boxcar(self.img, 2))[self.good])
        self.ctr = np.array(POINTS[field])
        self.anchor = np.array([3600 * np.cos(DEG * self.ctr[1]), 3600])
        self.wcs = WCS(h)
        self.corner = np.array([x0, y0])
        xy = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]])
        pix = self.wcs.all_world2pix(self.ctr + xy / self.anchor, 0) - self.corner
        self.native = affine(xy, pix)
        self.trans = self.native.copy()
        self.phot = 1.0
        self.stars = self.find()
        self.cat = self.sky_xy(self.stars[:, :2])

    def pixel(self, xy):
        return transform(xy, self.trans)

    def sky_xy(self, pixel):
        return (pixel - self.trans[2]) @ np.linalg.inv(self.trans[:2])

    def patch(self, pix, n):
        x, y = np.round(pix).astype(int)
        sl = np.s_[y - n : y + n + 1, x - n : x + n + 1]
        yy, xx = np.mgrid[-n : n + 1, -n : n + 1]
        return self.img[sl], xx + x - pix[0], yy + y - pix[1], self.good[sl]

    def aperture(self, xy, radius=0.12, sky=(0.35, 0.60)):
        pix = self.pixel(xy)
        n = int(np.ceil(sky[1] / self.scale))
        if np.min(np.minimum(pix, np.array(self.img.shape[::-1]) - 1 - pix)) < n + 1:
            return np.nan
        z, dx, dy, good = self.patch(pix, n)
        r = np.hypot(dx, dy) * self.scale
        if not good[r < radius + self.scale * 0.7].all():
            return np.nan
        ring = z[(r >= sky[0]) & (r <= sky[1]) & good]
        if len(ring) < 15:
            return np.nan
        for _ in range(3):
            med = np.median(ring)
            ring = ring[np.abs(ring - med) < 3 * max(robust(ring), self.sigma)]
        return np.sum((z - np.median(ring)) * disk(dx, dy, radius / self.scale)) * self.phot

    def find(self, detector=False):
        z = self.img
        smooth = (
            sum(
                np.roll(z, (j, i), axis=(0, 1)) * w
                for i, j, w in [
                    (0, 0, 4),
                    (-1, 0, 2),
                    (1, 0, 2),
                    (0, -1, 2),
                    (0, 1, 2),
                    (-1, -1, 1),
                    (-1, 1, 1),
                    (1, -1, 1),
                    (1, 1, 1),
                ]
            )
            / 16
        )
        smooth -= boxcar(smooth)
        mask = (
            self.good
            & (smooth > 5 * robust(smooth[self.good]))
            & ((z - boxcar(z)) > 3 * self.sigma)
        )
        for i in (-1, 0, 1):
            for j in (-1, 0, 1):
                if i or j:
                    mask &= smooth > np.roll(smooth, (j, i), axis=(0, 1))
        mask[:10, :] = mask[-10:, :] = mask[:, :10] = mask[:, -10:] = False
        iy, ix = np.where(mask)
        order = np.argsort(-smooth[iy, ix])[:1200]
        if len(order) == 0:
            return np.zeros((0, 6))
        ix, iy = ix[order], iy[order]
        jy, jx = np.mgrid[-7:8, -7:8]
        yy, xx = iy[:, None, None] + jy, ix[:, None, None] + jx
        p = z[yy, xx]
        ann = jx * jx + jy * jy >= 25
        p = p - np.median(p[:, ann], axis=1)[:, None, None]
        x, y = ix.astype(float), iy.astype(float)
        for _ in range(8):
            d2 = (xx - x[:, None, None]) ** 2 + (yy - y[:, None, None]) ** 2
            w = p * np.exp(-d2 / (2 * 1.22**2))
            total = np.maximum(w.sum(axis=(1, 2)), self.sigma * 0.1)
            x = ix + np.clip((jx * w).sum(axis=(1, 2)) / total, -1.6, 1.6)
            y = iy + np.clip((jy * w).sum(axis=(1, 2)) / total, -1.6, 1.6)
        f = np.sum(p * (d2 < 3.2**2), axis=(1, 2))
        sharp = np.max(p[:, 6:9, 6:9], axis=(1, 2)) / np.maximum(f, 0.01)
        size = (w * d2).sum(axis=(1, 2)) / total
        ok = (
            (np.hypot(x - ix, y - iy) < 1.4)
            & (sharp > 0.07)
            & (sharp < 0.65)
            & (f > self.sigma * 10)
        )
        usable = self.good[yy, xx]
        if detector:
            ok &= usable[:, 6:9, 6:9].sum(axis=(1, 2)) >= 8
            ok &= usable[:, 4:-4, 4:-4].mean(axis=(1, 2)) >= 0.75
        else:
            ok &= usable[:, 4:-4, 4:-4].all(axis=(1, 2))
        ok &= (size > 0.23) & (size < 2.7)
        return np.column_stack([x, y, f, sharp, size, self.w[iy, ix] / self.weight])[ok]

    def align(self, ref):
        # Match without using either object itself. Keep every fourth match out of the fit.
        a, b = ref.cat, self.cat
        ir = np.where(norm(a) > 0.9)[0][:500]
        js = np.where(norm(b) > 0.9)[0][:700]
        delta = b[js][None, :, :] - a[ir][:, None, :]
        if not len(ir) or not len(js):
            raise ValueError(f"{self.root}: no usable sources")
        close = delta[norm(delta) < 0.25]
        bins = np.arange(-0.275, 0.276, 0.05)
        counts, bx, by = np.histogram2d(*close.T, bins=(bins, bins))
        u, v = np.unravel_index(np.argmax(counts), counts.shape)
        diff = np.array([bx[u] + 0.025, by[v] + 0.025])
        for _ in range(3):
            sel = close[norm(close - diff) < 0.08]
            diff = np.median(sel, axis=0)
        dist = norm(delta - diff)
        nn = dist.argmin(axis=1)
        ii = np.arange(len(ir))
        good = (dist[ii, nn] < 0.06) & (dist.argmin(axis=0)[nn] == ii)
        i, j = ir[good], js[nn[good]]
        if len(i) < 7 or norm(diff) > 0.12:
            raise ValueError(f"{self.root} only {len(i)} stellar matches, shift {diff}")
        hold = np.arange(len(i)) % 4 == 0
        use = ~hold
        for _ in range(5):
            if use.sum() >= 16:
                m = affine(a[i[use]], self.stars[j[use], :2])
            else:
                m = self.native.copy()
                m[2] += np.median(self.stars[j[use], :2] - transform(a[i[use]], m), axis=0)
            off = (self.stars[j, :2] - transform(a[i], m)) * self.scale
            use = ~hold & (norm(off) < max(0.012, 3.5 * robust(off.ravel())))
        self.trans = m
        self.cat = self.sky_xy(self.stars[:, :2])
        self.standards = (i[use], j[use], i[hold], j[hold])
        self.registration = [
            len(i),
            int(use.sum()),
            int(hold.sum()),
            *np.round(diff * 1000, 1),
            *np.round(np.percentile(norm(off[hold]) * 1000, [50, 90]), 1),
        ]
        ratio = ref.stars[i[use], 2] / self.stars[j[use], 2]
        if self.filter == ref.filter and self.root != ref.root:
            coords = a[i[use]][:140]
            f1 = np.array([ref.aperture(p) for p in coords])
            f2 = np.array([self.aperture(p) for p in coords])
            valid = (f1 > 250) & (f2 > 250) & (f1 < 5000) & (f2 < 5000)
            if valid.sum() >= 7:
                ratio = f1[valid] / f2[valid]
        self.phot = np.median(ratio) if self.filter == ref.filter else 1.0
        self.phot_scatter = robust(ratio)


@lru_cache(maxsize=3)
def load(field="B"):
    frames = [Frame(root, field) for root in VISITS]
    ref = frames[0]
    for f in frames:
        f.align(ref)
    return frames


def interp(img, xy):
    x, y = xy[..., 0], xy[..., 1]
    ix, iy = np.floor(x).astype(int), np.floor(y).astype(int)
    u, v = x - ix, y - iy
    return (
        (1 - u) * (1 - v) * img[iy, ix]
        + u * (1 - v) * img[iy, ix + 1]
        + (1 - u) * v * img[iy + 1, ix]
        + u * v * img[iy + 1, ix + 1]
    )


STEP = 0.025
Y, X = np.mgrid[-26:27, -26:27] * STEP
XY = np.stack((X, Y), axis=-1)
R = norm(XY)
RING = (R >= 0.32) & (R <= 0.46)
SCENE = np.array([[0.010, 0.0], [-0.007, -0.124], [0.157, -0.069], [-0.094, -0.071]])


def frame_at(name, field="B"):
    if name in VISITS:
        return load(field)[VISITS.index(name)]
    f = Frame(name, field)
    f.align(load(field)[0])
    return f


def observed(f, positions):
    xy = XY + np.asarray(positions).reshape(-1, 1, 1, 2)
    pix = f.pixel(xy)
    z = interp(f.img, pix) * f.phot * (STEP / f.scale) ** 2
    z -= np.median(z[:, RING], axis=1)[:, None, None]
    return z


def psf_indices(f):
    s = f.stars
    positions = s[:, :2]
    distances = norm(positions[:, None, :] - positions[None, :, :]) * f.scale
    distances[np.arange(len(s)), np.arange(len(s))] = np.inf
    close = np.max(np.where(distances < 0.32, s[:, 2][None, :], 0), axis=1) / s[:, 2]
    margin = (
        np.min(np.minimum(positions, np.array(f.img.shape[::-1]) - 1 - positions), axis=1)
        * f.scale
    )
    sel = (
        (margin > 1.04) & (norm(f.cat) > 1) & (s[:, 5] > 0.65) & (s[:, 5] < 1.5) & (close < 0.28)
    )
    sel &= (s[:, 2] > max(280, f.sigma * 60)) & (s[:, 2] < 60000)
    sel &= (s[:, 4] > 0.40) & (s[:, 4] < 2.15) & (s[:, 3] > 0.09) & (s[:, 3] < 0.46)
    keep = np.where(sel)[0]
    return keep[np.argsort(-s[keep, 2])][:85]


def psf(f, group=0):
    allowed = psf_indices(f)
    if group:
        allowed = allowed[(group - 1) :: 2]
    if len(allowed) < 5:
        raise ValueError(f"{f.root} only {len(allowed)} PSF stars")
    a = observed(f, f.cat[allowed])
    a /= np.maximum(1.0, a[:, R < 0.12].sum(axis=1))[:, None, None]
    center = np.median(a, axis=0)
    residual = norm((a - center)[:, R < 0.24])
    use = residual <= np.percentile(residual, 70)
    p = np.median(a[use], axis=0)
    p -= np.median(p[(R >= 0.24) & (R < 0.28)])
    p *= np.clip((0.265 - R) / 0.055, 0.0, 1.0)
    p /= p[R < 0.12].sum()
    return p, allowed[use]


def convolve(a, b):
    # Circular FFT convolution gives the linear result in the inner 0.35 arcsec.
    kernel = np.fft.rfft2(np.fft.ifftshift(b))
    return np.fft.irfft2(np.fft.rfft2(a, axes=(-2, -1)) * kernel, s=a.shape[-2:], axes=(-2, -1))


class Matched:
    def __init__(self, frames, group=0):
        self.frames = frames
        profiles, self.index = zip(*(psf(f, group) for f in frames))
        self.profiles = np.array(profiles)
        self.groups = (slice(0, 3), slice(3, 4), slice(4, 8), slice(4, 6), slice(6, 8))
        self.p = [self.profiles[g].mean(axis=0) for g in self.groups]
        self.cross = [convolve(p, self.p[1]) for p in self.p]

    def stamps(self, positions):
        return np.array([observed(f, positions) for f in self.frames])

    def subtract(self, stamps):
        data = [stamps[g].mean(axis=0) for g in self.groups]
        return [convolve(z, self.p[1]) - convolve(data[1], p) for z, p in zip(data, self.p)]


def rounded(z, n=3):
    return np.round(z, n).tolist()


def clipped_sky(values):
    med = np.median(values, axis=1)
    width = np.maximum(robust(values, axis=1), 0.01)
    keep = np.abs(values - med[:, None]) < 3 * width[:, None]
    return np.nanmedian(np.where(keep, values, np.nan), axis=1)


def star_data(f, index):
    pos = f.stars[index, :2]
    n = int(np.ceil(0.39 / f.scale))
    ctr = np.rint(pos).astype(int)
    yy, xx = np.mgrid[-n : n + 1, -n : n + 1]
    offsets = np.stack((xx.ravel(), yy.ravel()), axis=-1)
    pixels = ctr[:, None, :] + offsets
    z = f.img[pixels[:, :, 1], pixels[:, :, 0]]
    q = pixels - pos[:, None, :]
    r = norm(offsets) * f.scale
    sky = clipped_sky(z[:, (r > 0.28) & (r < 0.37)])
    z = z - sky[:, None]
    area = disk(q[:, :, 0], q[:, :, 1], 0.12 / f.scale)
    flux = np.sum(z * area, axis=1)
    normalized = z / np.maximum(flux, 1.0)[:, None]
    # Remove grossly blended or nonstellar training examples.
    quality = (flux > 0) & (np.max(normalized, axis=1) < 0.50)
    outer = (norm(q) * f.scale > 0.15) & (norm(q) * f.scale < 0.26)
    score = np.max(np.where(outer, np.abs(normalized), 0), axis=1)
    quality &= score <= np.percentile(score, 75)
    if getattr(f, "chip", None) is not None:
        present = f.good[pixels[:, :, 1], pixels[:, :, 0]]
        quality &= np.all((norm(q) * f.scale >= 0.063) | present, axis=1)
        normalized[~present] = np.nan
    return q[quality], normalized[quality], index[quality]


def smooth_grid(values, width):
    t = np.arange(-5, 6)
    g = np.exp(-0.5 * (t / width) ** 2)
    g /= g.sum()
    for axis in (0, 1):
        values = sum(w * np.roll(values, int(k), axis) for k, w in zip(t, g))
    return values


class Profile:
    """Effective PSF learned from the stars' samples at their native phases."""

    def __init__(self, f, group=0, bandwidth=0.18, pool=()):
        ix = psf_indices(f)
        if group:
            ix = ix[(group - 1) :: 2]
        q, value, self.ix = star_data(f, ix)
        if pool:
            assert not group
            other = [star_data(g, psf_indices(g)) for g in pool if g is not f]
            q = np.concatenate([q] + [item[0] for item in other])
            value = np.concatenate([value] + [item[1] for item in other])
            self.ix = np.concatenate([self.ix] + [item[2] for item in other])
        if len(self.ix) < 8:
            raise ValueError(f"{f.root}: {len(self.ix)} training stars")
        self.sampling = 6
        self.n = int(math.ceil(0.33 / f.scale)) * self.sampling
        m = 2 * self.n + 1
        u = self.n + q.reshape(-1, 2) * self.sampling
        ind = np.floor(u).astype(int)
        use = ((ind >= 0) & (ind < m - 1)).all(axis=1) & np.isfinite(value.ravel())
        u, ind, amplitude = u[use], ind[use], value.ravel()[use]
        alpha = u - ind
        sw = np.zeros(m * m)
        sv = np.zeros(m * m)
        for x in (0, 1):
            for y in (0, 1):
                w = (1 - np.abs(alpha[:, 0] - x)) * (1 - np.abs(alpha[:, 1] - y))
                k = ind[:, 0] + x + (ind[:, 1] + y) * m
                sw += np.bincount(k, w, minlength=m * m)
                sv += np.bincount(k, w * amplitude, minlength=m * m)
        nums = smooth_grid(sv.reshape(m, m), bandwidth * self.sampling)
        dens = smooth_grid(sw.reshape(m, m), bandwidth * self.sampling)
        values = nums / np.maximum(dens, 0.0001)
        yy, xx = np.mgrid[-self.n : self.n + 1, -self.n : self.n + 1] / self.sampling
        r = np.hypot(xx, yy) * f.scale
        values -= np.median(values[(r > 0.26) & (r < 0.30)])
        values *= np.clip((0.25 - r) / 0.05, 0, 1)
        values /= (values * (r < 0.12)).sum() / self.sampling**2
        self.values = values
        self.integral = values.sum() / self.sampling**2

    def __call__(self, delta):
        index = np.clip(self.n + self.sampling * delta, 0.01, 2 * self.n - 0.01)
        return interp(self.values, index)


@lru_cache(maxsize=1)
def webb():
    return frame_at("jw115")


def reference_scene():
    f = webb()
    xy = f.cat[norm(f.cat) < 0.4]
    coords = []
    for guess in SCENE[:3]:
        k = np.argmin(norm(xy - guess))
        if norm(xy[k] - guess) >= 0.065:
            raise ValueError("A required F115W peak is missing")
        coords.append(xy[k])
    if len(np.unique(coords, axis=0)) != 3:
        raise ValueError("F115W does not give three distinct peaks")
    return np.array(coords)


def scene_for(name):
    stars = reference_scene()
    if name == "webb":
        return stars
    if name == "webb4":
        return np.vstack((stars, SCENE[3]))
    if name == "three":
        return SCENE[:3].copy()
    if name == "four":
        return SCENE.copy()
    if name == "one":
        return stars[:1].copy()
    if name == "hst":
        return np.vstack(([0.0208, -0.0008], SCENE[1:3]))
    if name == "south":
        return stars[:2].copy()
    raise ValueError("scene should be webb, webb4, three, four, one, hst or south")


def geometry(f, centers, radius):
    # Fixed integer window for each trial and model. Science pixels are never resampled.
    centers = np.atleast_2d(centers)
    c = f.pixel(centers)
    margin = int(np.ceil(radius / f.scale)) + 1
    yy, xx = np.mgrid[-margin : margin + 1, -margin : margin + 1]
    pix = np.rint(c).astype(int)[:, None, :] + np.stack((xx.ravel(), yy.ravel()), axis=-1)
    delta = pix - c[:, None, :]
    xi, yi = pix[:, :, 0], pix[:, :, 1]
    z = f.img[yi, xi] * f.phot
    valid = (norm(delta) * f.scale <= radius) & f.good[yi, xi]
    return delta, z, valid, f.w[yi, xi] / f.weight


def design(f, profile, delta, scene, order):
    xy = np.asarray(scene) @ f.trans[:2]
    templates = [profile(delta - v) for v in xy]
    x, y = [t * f.scale / 0.2 for t in (delta[:, :, 0], delta[:, :, 1])]
    terms = [np.ones_like(x)]
    if order >= 1:
        terms.extend((x, y))
    if order >= 2:
        terms.extend((x * x, x * y, y * y))
    return np.stack(templates + terms, axis=2)


def fit_batch(f, profile, centers, scene, radius=0.22, order=1):
    delta, z, valid, weights = geometry(f, centers, radius)
    a = design(f, profile, delta, scene, order)
    op = np.linalg.pinv(a * valid[:, :, None])
    params = (op @ z[:, :, None])[:, :, 0]
    residual = z - (a @ params[:, :, None])[:, :, 0]
    rss = np.sum(residual**2 * valid, axis=1)
    return params, rss, valid.sum(axis=1), np.sqrt(np.sum(op[:, 0, :] ** 2, axis=1))


def peak_scan(f, profile, scene, grid, radius=0.22, order=1):
    delta, z, good, _ = geometry(f, [[0, 0]], radius)
    delta = delta[:, good[0]]
    z = z[:, good[0]]
    a = design(f, profile, delta, scene[1:], order)[0]
    remove = np.linalg.pinv(a)
    clean = z[0] - a @ (remove @ z[0])
    trial = profile(delta[0][None, :, :] - (grid @ f.trans[:2])[:, None, :])
    trial -= (trial @ remove.T) @ a.T
    amp = (trial @ clean) / (trial * trial).sum(axis=1)
    merit = (trial @ clean) * np.maximum(amp, 0.0) / (f.sigma * f.phot) ** 2
    return merit, amp


def optimize(frames, profiles, scene, indices, radius=0.22, order=1):
    center = scene[0].copy()
    for step in (0.008, 0.001):
        y, x = np.mgrid[-8:9, -8:9] * step
        grid = center + np.column_stack((x.ravel(), y.ravel()))
        scores, amps = zip(
            *(peak_scan(frames[k], profiles[k], scene, grid, radius, order) for k in indices)
        )
        score = np.sum(scores, axis=0)
        k = np.argmax(score)
        center = grid[k]
    return [*center, np.mean(np.asarray(amps)[:, k])]


@lru_cache(maxsize=4)
def prepare(group=0, bandwidth=0.18):
    frames = load("B")
    return frames, [Profile(f, group, bandwidth) for f in frames]


def measurements(name="webb", group=0, radius=0.22, order=1, bandwidth=0.18):
    frames, profiles = prepare(group, bandwidth)
    scene = scene_for(name)
    samples = []
    for f, p in zip(frames, profiles):
        pars, rss, n, err = fit_batch(f, p, [[0, 0]], scene, radius, order)
        rms = math.sqrt(rss[0] / (n[0] - pars.shape[1]))
        samples.append([*pars[0, : len(scene)], rms, rms * err[0]])
    flux = np.array(samples)[:, 0]
    scan = [
        optimize(frames, profiles, scene, g, radius, order)
        for g in ((0, 1, 2), (4, 5, 6, 7), (4, 5), (6, 7))
    ]
    return dict(
        scene=rounded(scene, 5),
        profiles=[len(p.ix) for p in profiles],
        sums=rounded([p.integral for p in profiles]),
        measurements=rounded(samples, 2),
        change=rounded(
            [
                flux[:3].mean() - flux[3],
                flux[4:].mean() - flux[3],
                flux[4:6].mean() - flux[3],
                flux[6:].mean() - flux[3],
            ],
            2,
        ),
        scan=rounded(scan, 5),
    )
