"""Select off-source positions with adequate coverage in all input images."""

import numpy as np
from photometry import norm, geometry


def valid_centers(frames, positions):
    keep = norm(positions) > 0.8
    for f in frames:
        pix = f.pixel(positions)
        edge = (
            np.min(np.minimum(pix, np.array(f.img.shape[::-1]) - 1 - pix), axis=1)
            * f.scale
        )
        keep &= edge > 1.05
        k = np.flatnonzero(keep)
        _, _, good, weight = geometry(f, positions[k], 0.26)
        delta = f.pixel(positions[k])
        n = int(np.ceil(0.26 / f.scale)) + 1
        yy, xx = np.mgrid[-n : n + 1, -n : n + 1]
        pixoff = np.stack((xx.ravel(), yy.ravel()), axis=-1)
        dist = norm(np.rint(delta)[:, None, :] + pixoff - delta[:, None, :]) * f.scale
        keep[k] &= np.all((dist > 0.22) | ((weight > 0.4) & good), axis=1)
        keep[k] &= np.nanmedian(np.where(dist < 0.14, weight, np.nan), axis=1) > 0.65
    return positions[keep]
