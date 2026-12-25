"""After inspecting the differences, stress-test their shared 2015 reference."""

import numpy as np
import photometry as phot
from photometry import norm, rounded
from validation import find_peaks, controls, reference, changes
import exposures

NORTH = np.array([0.06, 0.25])
LOW = ("icuq03ksq", "icuq03kvq")


# After seeing the common negative patch, search near (+60,+250) mas.
# This is a nuisance fit, not a search for another astrophysical source.
def northern_peak(model):
    stamps = model.stamps([NORTH])
    maps = model.subtract(stamps)
    peaks = np.stack([find_peaks(-maps[k], model.cross[k], 0.21)[0] + NORTH for k in (0, 2)])
    return peaks


def split_reference():
    frames = phot.load()
    scene = phot.scene_for("webb")
    center = scene[0]
    web = phot.webb()
    maps = phot.Matched(frames)
    peaks = northern_peak(maps)
    coords = peaks.mean(axis=0)
    nearby = web.cat[norm(web.cat) < 0.42]
    # A gain from aperture standards is used only to match image brightness.
    ref = np.array(exposures.reference_catalog()["reference"])
    apertures = np.array([frames[0].aperture(p) for p in ref[:, :2]])
    low = {}
    for name in LOW:
        ccd = exposures.Chip(name, ref)
        ap = np.array([ccd.aperture(p) for p in ref[:, :2]])
        use = (apertures > 250) & (apertures < 5000) & (ap > 250) & (ap < 5000)
        if use.sum() < 5:
            raise ValueError(f"{name} only {use.sum()} aperture standards")
        ccd.phot = np.median(apertures[use] / ap[use])
        # Chip.img holds zero relative to the global sky at flagged pixels.
        # Use this noisy split to check localization only. The independent
        # flux fit in exposures.py masks flagged samples explicitly.
        swap = phot.Matched(frames[:3] + [ccd] + frames[4:])
        observed = swap.subtract(swap.stamps([[0.0, 0.0]]))
        loc = np.stack([find_peaks(observed[k], swap.cross[k])[0] for k in (0, 2)])
        lows = []
        for pt in (center, coords):
            x, y = ccd.pixel(pt)
            yy, xx = np.mgrid[-8:9, -8:9]
            i, j = xx + int(round(float(x))), yy + int(round(float(y)))
            near = np.hypot(i - x, j - y) * ccd.scale
            lows.append(
                dict(
                    xy=rounded([x + ccd.corner[0], y + ccd.corner[1]], 2),
                    flags=[int((~ccd.good[j, i] & (near < r)).sum()) for r in (0.08, 0.12, 0.22)],
                    max_residual_snr=round(
                        float(
                            np.nanmax((ccd.img[j, i] / (ccd.err[j, i] * ccd.factor))[near < 0.08])
                        ),
                        2,
                    ),
                )
            )
        low[name] = dict(
            standards=int(use.sum()),
            ap_gain=round(float(ccd.phot), 4),
            registration=ccd.registration,
            psf_count=len(swap.index[3]),
            loc_mas=rounded(loc * 1000.0, 3),
            north_mas=rounded(northern_peak(swap) * 1000.0, 2),
            health=lows,
        )
    mixed = []
    for a, b in (LOW, LOW[::-1]):
        pos1 = np.array(low[a]["loc_mas"][0])
        pos2 = np.array(low[b]["loc_mas"][1])
        mixed.append(
            dict(
                early_reference=a,
                late_reference=b,
                delta_mas=rounded(pos2 - pos1, 2),
                distance_mas=round(float(norm(pos2 - pos1)), 3),
            )
        )
    return dict(
        negative_peaks_mas=rounded(1000 * peaks, 2),
        webb_nearby_mas=rounded(1000 * nearby, 2),
        low=low,
        mixed=mixed,
    )


def refit(scene, radius, order, max_north=None):
    frames, profiles = phot.prepare()
    pts = reference()[0][::2]
    sky = controls()[0][:200]
    places = np.vstack(([[0.0, 0.0]], pts, sky))
    flux = []
    for f, p in zip(frames, profiles):
        delta, z, valid, _ = phot.geometry(f, places, radius)
        if max_north is not None:
            valid &= (delta @ np.linalg.inv(f.trans[:2]))[:, :, 1] <= max_north
        design = phot.design(f, p, delta, scene, order)
        pars = np.linalg.pinv(design * valid[:, :, None]) @ z[:, :, None]
        flux.append(pars[:, : len(scene), 0])
    flux = np.array(flux).transpose(1, 2, 0)
    train = flux[1 : 1 + len(pts), 0, :]
    gain = 1.0 / np.median(train / train[:, :3].mean(axis=1)[:, None], axis=0)
    star = changes(flux[0] * gain)
    bkg = changes(flux[-len(sky) :, 0] * gain)
    return dict(
        radius=radius,
        order=order,
        north_limit=max_north,
        nstars=len(scene),
        change=rounded(star, 3),
        central=rounded(flux[0, 0, :] * gain, 2),
        control_sd=round(float(np.std(bkg[:, 1], ddof=1)), 2),
        control_above=int((bkg[:, 1] >= star[0, 1]).sum()),
    )


def sky_checks():
    frames = phot.load()
    scene = phot.scene_for("webb")
    peak = northern_peak(phot.Matched(frames)).mean(axis=0)
    four = np.vstack((scene, peak))
    results = [refit(four, r, o) for r in (0.22, 0.26, 0.30) for o in (0, 1, 2)]
    results.extend(refit(scene, 0.22, 1, y) for y in (0.10, 0.15, None))
    return dict(north_mas=rounded(peak * 1000, 3), results=results)
