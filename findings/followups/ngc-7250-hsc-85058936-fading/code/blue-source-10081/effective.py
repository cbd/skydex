"""Empirical radial templates adapted from the companion long-wavelength check."""

import numpy as np
import photometry as phot


def candidates(f):
    pix = f.stars[:, :2]
    flux, sharp, size = f.stars[:, 2:5].T
    distance = phot.norm(pix[:, None, :] - pix[None, :, :]) * f.scale
    np.fill_diagonal(distance, np.inf)
    crowd = np.where(distance < 0.36, flux[None, :], 0.0).max(axis=1) / flux
    edge = np.minimum(pix, np.array(f.img.shape[::-1]) - 1 - pix).min(axis=1) * f.scale
    take = (
        (phot.norm(f.cat) > 0.9)
        & (edge > 0.8)
        & (crowd < 0.25)
        & (flux > max(300.0, 70 * f.sigma))
        & (flux < 30000.0)
        & (sharp > 0.085)
        & (sharp < 0.30)
        & (size > 0.50)
        & (size < 2.10)
    )
    idx = np.flatnonzero(take)
    if not len(idx):
        raise ValueError("no isolated profile stars")
    d, z, valid, _ = phot.geometry(f, f.cat[idx], 0.55)
    cut = np.all(valid | (phot.norm(d) * f.scale > 0.42), axis=1)
    idx = idx[cut]
    return idx[np.argsort(-flux[idx])]


class Empirical:
    """Median radial profile, same detector and filter, no assumed analytic shape."""

    def __init__(self, f, ix, radius):
        self.indices = ix
        if len(ix) < 12:
            raise ValueError(f"only {len(ix)} useful profiles")
        d, z, valid, _ = phot.geometry(f, f.cat[ix], 0.62)
        radii = phot.norm(d) * f.scale
        sky = np.nanmedian(np.where(valid & (radii >= 0.43), z, np.nan), axis=1)
        area = phot.disk(d[:, :, 0], d[:, :, 1], radius / f.scale)
        z = z - sky[:, None]
        flux = (z * area).sum(axis=1)
        if np.any(flux <= 0):
            raise ValueError("nonpositive normalization star")
        z /= flux[:, None]
        self.grid = np.arange(0, 0.451, 0.005)
        # Give each source equal influence at each radius. Broaden the kernel
        # slightly near r=0 to avoid fitting one particular detector phase.
        values = []
        for r in self.grid:
            w = valid * np.exp(-0.5 * ((radii - r) / 0.0125) ** 2)
            per_star = (w * z).sum(axis=1) / np.maximum(w.sum(axis=1), 1e-12)
            selected = w.sum(axis=1) > 0.08
            if not selected.any():
                selected = w.sum(axis=1) > 0.001
            if not selected.any():
                raise ValueError(f"unsampled radius {r}")
            values.append(np.median(per_star[selected]))
        values = np.array(values)
        values -= np.median(values[self.grid >= 0.4])
        values *= np.clip((0.445 - self.grid) / 0.05, 0.0, 1.0)
        self.scale = f.scale
        self.values = values
        n = int(np.ceil(radius * 16 / f.scale)) + 1
        y, x = np.mgrid[-n : n + 1, -n : n + 1] / 16
        v = self(np.stack((x, y), axis=2))
        norm = v[np.hypot(x, y) * f.scale < radius].sum() / 16**2
        if norm <= 0:
            raise ValueError("profile has no central flux")
        self.values /= norm

    def __call__(self, delta):
        return np.interp(
            phot.norm(delta) * self.scale, self.grid, self.values, right=0.0
        )
