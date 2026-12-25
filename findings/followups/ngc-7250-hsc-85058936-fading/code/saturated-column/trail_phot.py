"""Check the edge of the aperture against real detector pixels, in sky coordinates."""

from collections import defaultdict
import math

import numpy as np

from trail_input import require

P = (334.580898, 40.555170)
B = (334.573752, 40.567317)
H = (334.583555, 40.546721)
GAIA = (334.5829851168341, 40.54915548032255)  # Gaia DR3 1957256114785063936
MOTION = (15.54699631, -8.51295270)  # mas per year, east and north
ANGLES = tuple((math.cos(i * math.pi / 4), math.sin(i * math.pi / 4)) for i in range(8))
SHIFTS = [(0.0, 0.0)] + [(1.2 * e, 1.2 * n) for e, n in ANGLES]
RADII = (80, 120, 160, 200)
SUB = 32
SAT = 256


def scale(dec):
    return np.array((math.cos(math.radians(dec)), 1.0)) * 3600


def direction(w, position):
    center = w.all_world2pix([position], 0)[0]
    u, v = w.all_pix2world(center + np.eye(2), 0)
    jac = (np.array([u, v]) - position) * scale(position[1])
    return center, jac


def offsets(catalogue):
    positions = np.array([[float(r["ra"]), float(r["dec"])] for r in catalogue])
    return (
        positions[:, None, :]
        + np.asarray(SHIFTS) / np.array([scale(d) for d in positions[:, 1]])[:, None, :]
    )


def distance(quad):
    """Distance to a convex pixel footprint, including its interior."""
    end = np.roll(quad, -1, axis=0)
    crosses = quad[:, 0] * end[:, 1] - quad[:, 1] * end[:, 0]
    if np.min(crosses) >= 0 or np.max(crosses) <= 0:
        return 0.0
    step = end - quad
    t = np.clip(-np.sum(quad * step, axis=1) / np.sum(step * step, axis=1), 0.0, 1.0)
    return float(np.min(np.linalg.norm(quad + t[:, None] * step, axis=1)))


def search(w, chip, dq, centres, out):
    """Find sky distances in mas to the nearest saturated centre and the nearest pixel."""
    y, x = np.nonzero((dq & SAT) != 0)
    native = np.column_stack((x, y))
    lookup = defaultdict(list)
    for i, (a, b) in enumerate(native):
        lookup[int(a) // 16, int(b) // 16].append(i)
    corners = np.array([[-0.5, -0.5], [0.5, -0.5], [0.5, 0.5], [-0.5, 0.5]])
    cells = (native[:, None, :] + corners).reshape(-1, 2)
    sky = w.all_pix2world(native, 0)
    edges = w.all_pix2world(cells, 0).reshape(-1, 4, 2)
    xy = w.all_world2pix(
        centres.reshape(-1, 2), 0, quiet=True, maxiter=50, tolerance=1e-6
    )
    ny, nx = dq.shape
    safe = np.isfinite(xy).all(axis=1) & (
        np.minimum(xy, [nx - 1, ny - 1] - xy) >= 9
    ).all(axis=1)
    tested = 0
    for i in np.flatnonzero(safe):
        j, k = divmod(int(i), len(SHIFTS))
        position = centres[j, k]
        tx, ty = np.floor(xy[i] / 16).astype(int)
        nearby = [
            m
            for a in range(tx - 1, tx + 2)
            for b in range(ty - 1, ty + 2)
            for m in lookup.get((a, b), ())
        ]
        require(out[j][k] is None, "overlapping chips")
        centre = edge = 999.0
        if nearby:
            conv = scale(position[1]) * 1000
            d = np.linalg.norm((sky[nearby] - position) * conv, axis=1)
            close = np.flatnonzero(d <= 270.0)
            if len(close):
                centre = float(min(d))
                edge = min(
                    distance((edges[nearby[m]] - position) * conv) for m in close
                )
                require(
                    edge <= centre + 1.0e-4 and centre - edge < 40,
                    "inconsistent footprint",
                )
        out[j][k] = (chip, centre, edge)
        tested += int(k == 0)
    return dict(centres=tested, projections=int(safe.sum()), saturated=len(x))


def grouped(out, catalogue):
    results = []
    for radius in RADII:
        for typ, index in (("centre", 1), ("cell", 2)):
            for k, (u, v) in enumerate(SHIFTS):
                both = []
                each = [0, 0]
                either = 0
                n = 0
                for j, r in enumerate(catalogue):
                    first, second = [a[j][k] for a in out]
                    if first is None or second is None:
                        continue
                    n += 1
                    seen = (first[index] <= radius, second[index] <= radius)
                    either += int(any(seen))
                    for i in (0, 1):
                        each[i] += int(seen[i])
                    if all(seen):
                        both.append(r["selected"] + "-" + r["id"])
                results.append(
                    dict(
                        radius_mas=radius,
                        rule=typ,
                        offset=k,
                        covered=n,
                        ks=each[0],
                        kv=each[1],
                        either=either,
                        both=len(both),
                        keys=both,
                    )
                )
    return results


def photometry(w, sci, dq, position, shifts=False):
    """Signed sums in electrons. A masked partial area is never filled in."""
    centre, jac = direction(w, position)
    x, y = np.rint(centre).astype(int)
    ny, nx = sci.shape
    require(23 <= x < nx - 23 and 23 <= y < ny - 23, "edge of aperture")
    yy, xx = np.mgrid[y - 22 : y + 23, x - 22 : x + 23]
    coords = np.column_stack((xx.ravel(), yy.ravel()))
    values = sci[yy, xx].astype(float).ravel()
    flags = dq[yy, xx].ravel()
    require(np.isfinite(values).all(), "invalid flux")
    sky = (w.all_pix2world(coords, 0) - position) * scale(position[1])
    d = np.linalg.norm(sky, axis=1)
    annulus = values[(d >= 0.35) & (d <= 0.60) & (flags == 0)]
    for _ in range(5):
        median = np.median(annulus)
        sigma = np.std(annulus)
        if sigma <= 0:
            break
        new = annulus[np.abs(annulus - median) <= 3 * sigma]
        if len(new) == len(annulus):
            break
        annulus = new
    require(len(annulus) > 100, "too little usable sky")
    bg = float(np.median(annulus))
    inner = d < 0.25
    coords = coords[inner]
    flux = values[inner] - bg
    flags = flags[inner]
    i, j = np.mgrid[0:SUB, 0:SUB]
    grid = (np.column_stack((i.ravel(), j.ravel())) + 0.5) / SUB - 0.5
    subpixels = (coords[:, None, :] + grid).reshape(-1, 2)
    subsky = (w.all_pix2world(subpixels, 0) - position) * scale(position[1]) * 1000
    subsky = subsky.reshape(len(flux), SUB * SUB, 2)

    def at(r, shift=(0.0, 0.0)):
        inside = np.sum((subsky - shift) ** 2, axis=2) <= r * r
        area = np.mean(inside, axis=1)
        light = area * flux
        peak = int(np.argmax(np.where(area > 0, light, -np.inf)))
        sat = (flags & SAT) != 0
        col = coords[:, 0] == coords[peak, 0]
        total = float(np.sum(light))
        return dict(
            radius_mas=r,
            east_mas=float(shift[0]),
            north_mas=float(shift[1]),
            electrons=total,
            saturated_e=float(light[sat].sum()),
            peak_column_e=float(light[col].sum()),
            clean_e=float(light[flags == 0].sum()),
            area_pix=float(area.sum()),
            excluded=float(area[flags != 0].sum() / area.sum()),
            sat_area=float(area[sat].sum() / area.sum()),
            peak=coords[peak].tolist(),
            dq=int(flags[peak]),
            peak_e=float(flux[peak] + bg),
            sat_pixels=int(np.count_nonzero(sat & (area > 0))),
        )

    observed = {str(r): at(r) for r in (80, 120, 160)}
    moved = (
        [at(120, (k * e, k * n)) for k in (5, 10, 20, 40) for e, n in ANGLES]
        if shifts
        else []
    )
    return dict(
        centre=centre.tolist(),
        sky_e=bg,
        n_sky=len(annulus),
        jac=jac.tolist(),
        nominal=observed,
        offsets=moved,
    )


def continuous(mask, y):
    require(bool(mask[y]), "no bright run through the aperture")
    low = y
    high = y
    while low > 0 and mask[low - 1]:
        low -= 1
    while high < len(mask) - 1 and mask[high + 1]:
        high += 1
    return [low, high, high - low + 1]


def profile(w, sci, dq, mjd, measured):
    # Identify the column by its closest saturated pixel centre, independent
    # of the size of its fractional contribution to the aperture.
    p = np.asarray(measured["centre"])
    x0, y0 = np.rint(p).astype(int)
    ys, xs = np.mgrid[y0 - 8 : y0 + 9, x0 - 8 : x0 + 9]
    chosen = (dq[ys, xs] & SAT) != 0
    require(chosen.any(), "no saturated column close to the catalogue aperture")
    points = np.column_stack((xs[chosen], ys[chosen]))
    delta = (w.all_pix2world(points, 0) - P) * scale(P[1]) * 1000
    nearest = np.linalg.norm(delta, axis=1)
    n = int(np.argmin(nearest))
    x, y = map(int, points[n])
    electrons = sci[:, x].astype(float)
    flags = dq[:, x]
    bright = continuous(electrons > 10000, y)
    sat = continuous((flags & SAT) != 0, y)
    i, j, count = bright
    around = sci[:, x - 8 : x + 9].astype(float)
    wings = np.nansum(around[:, :8], axis=1) + np.nansum(around[:, 9:], axis=1)
    best = i + int(np.argmax(wings[i : j + 1]))
    ys, xs = np.mgrid[best - 5 : best + 6, x - 8 : x + 9]
    weight = np.clip(sci[ys, xs].astype(float), 0, 50000) * (xs != x)
    centre = [float(np.average(v, weights=weight)) for v in (xs, ys)]
    location = w.all_pix2world([centre], 0)[0]
    years = (mjd - 51544.5) / 365.25 - 16
    prediction = np.asarray(GAIA) + np.asarray(MOTION) * years / (scale(GAIA[1]) * 1000)
    raw = float(np.linalg.norm((location - GAIA) * scale(GAIA[1])))
    sep = float(np.linalg.norm((location - prediction) * scale(GAIA[1])))
    same_col = int(np.count_nonzero(dq[best, x - 8 : x + 9] & SAT))
    here = int(np.count_nonzero(dq[y, x - 8 : x + 9] & SAT))
    result = dict(
        pixel=[x, y],
        nearest_mas=float(nearest[n]),
        runs_e=bright,
        runs_sat=sat,
        sums_e=float(electrons[i : j + 1].sum()),
        edge=i == 0 or j == len(flags) - 1,
        cross_width=[here, same_col],
        loc=centre,
        sky=location.tolist(),
        row=best,
        gaia_sep_arcsec=raw,
        gaia_moved_arcsec=sep,
    )
    profile_rows = [
        [k, float(electrons[k]), int(flags[k]), float(wings[k])]
        for k in range(len(electrons))
    ]
    return result, profile_rows
