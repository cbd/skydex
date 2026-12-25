"""Human-readable tables derived from the calibrated measurements."""

import csv
import io
import statistics as stats


def red(source, samples, name):
    def arrays(k):
        return source[k], {key: a.tolist() for key, a in samples[k].items()}

    s = io.StringIO(newline="")
    data = csv.writer(s, lineterminator="\n")
    if name == "visits":
        opt = source["optical"]
        bal = source["balance"]
        data.writerow(
            [
                "root",
                "date",
                "filter",
                "exposure_s",
                "held_out",
                "median_mas",
                "psf_stars",
                "phot_scale",
                "fit_nJy",
                "profile_in_ap_nJy",
                "plane_minus_sky_nJy",
                "residual_nJy",
                "aperture_nJy",
                "ap_close_nJy",
                "ap_inner_nJy",
                "ap_outer_nJy",
                "ap_masked_nJy",
                "fit_range_min_nJy",
                "fit_range_max_nJy",
                "census_position_ap_nJy",
            ]
        )
        for v, b in zip(opt["visits"], bal["visits"], strict=True):
            r = b["rings"]
            data.writerow(
                [
                    b["root"],
                    v["date"],
                    v["filter"],
                    v["exposure"],
                    v["registration"][2],
                    v["registration"][-2] if v["visit"] != "ic1395020" else "",
                    v["n_profile"],
                ]
                + [
                    f"{x:.6f}"
                    for x in (
                        v["calibration"],
                        b["fit"],
                        b["profile"],
                        r[2]["background_term"],
                        b["residual"],
                        r[2]["aperture"],
                        r[0]["aperture"],
                        r[1]["aperture"],
                        r[3]["aperture"],
                        b["masked"]["aperture"],
                        min(v["fits"].values()),
                        max(v["fits"].values()),
                        v["census_aperture"],
                    )
                ]
            )
    elif name == "field":
        meta, ctrl = arrays("controls")
        _, peaks = arrays("coincidence")
        match = {i: z for i, z in zip(peaks["grid_indices"], peaks["all"], strict=True)}
        data.writerow(
            [
                "index",
                "east_as",
                "north_as",
                "sky_sample",
                "sky_ap_sample",
                "sky_nJy_per_pixel",
                "log_scatter",
                "inner_minus_sky_nJy_per_pixel",
                "mean_fit_2013",
                "fit_2015",
                "mean_fit_2023",
                "mean_ap_2023",
                "gap_2023",
                "first_pair_fit",
                "last_pair_fit",
                "fold1_fit",
                "fold2_fit",
                "peak_dx_mas",
                "peak_dy_mas",
                "boundary",
            ]
        )
        for i, q in enumerate(ctrl["xy"]):
            f = ctrl["profile0"][i]
            ap = stats.mean(ctrl["aperture"][i][4:])
            peak = match.get(i)
            data.writerow(
                [
                    i,
                    round(q[0], 4),
                    round(q[1], 4),
                    int(i in meta["sets"]["sky"]),
                    int(i in meta["sets"]["sky_ap"]),
                ]
                + [
                    f"{x:.6f}"
                    for x in [
                        *ctrl["conditions"][i],
                        stats.mean(f[:3]),
                        f[3],
                        stats.mean(f[4:]),
                        ap,
                        stats.mean(f[4:]) - ap,
                        stats.mean(f[4:6]),
                        stats.mean(f[6:]),
                        stats.mean(ctrl["profile1"][i][4:]),
                        stats.mean(ctrl["profile2"][i][4:]),
                    ]
                ]
                + (
                    [int(peak[0]), int(peak[1]), int(peak[4])]
                    if peak is not None
                    else ["", "", ""]
                )
            )
    elif name == "injections":
        meta, _ = arrays("controls")
        data.writerow(
            [
                "fold",
                "grid_index",
                "added_nJy",
                "profile_nJy",
                "aperture_nJy",
                "profile_change_nJy",
                "aperture_change_nJy",
            ]
        )
        for f, k in enumerate(("one", "two"), 1):
            _, a = arrays(k)
            for i, index in enumerate(meta["sets"]["sky"]):
                baseline = None
                for t, flux in enumerate((0, 85, 170)):
                    pair = [
                        stats.mean(v[t][i][j] for v in a["samples"]) for j in (0, 1)
                    ]
                    if baseline is None:
                        baseline = pair
                    data.writerow(
                        [f, index, flux]
                        + [
                            f"{x:.6f}"
                            for x in [
                                *pair,
                                pair[0] - baseline[0],
                                pair[1] - baseline[1],
                            ]
                        ]
                    )
    else:
        raise ValueError(name)
    return s.getvalue().encode("ascii")


def write(path, fields, rows):
    with path.open("w", newline="") as fd:
        writer = csv.writer(fd, lineterminator="\n")
        writer.writerow(fields.split())
        for row in rows:
            assert len(row) == len(fields.split())
            writer.writerow([f"{v:.6f}" if isinstance(v, float) else v for v in row])


def exposures(path, frames):
    def values(key, r):
        ap = r.get("aperture", {})
        return [
            key,
            r["visit"],
            r["chip"],
            r["exposure"],
            r["reg"][0],
            r["reg"][1],
            r["reg"][-2],
            r["bad_core"],
            r["bad_fit"],
            r["pixfit"],
            r["n"],
            r["total"],
            r["n_cal"],
            int(r["clean"]),
            r["gain"],
            r["native"],
            r["calibrated"],
            r["statistical"],
            *r["swap"],
            ap.get("partial", ""),
            ap.get("lost_fraction", ""),
        ]

    write(
        path,
        "root visit chip exposure_s matches held_out median_mas bad_core bad_fit pixels_fit "
        "retained total calibrators usable gain raw_profile_nJy profile_nJy formal_only_nJy "
        "half1_nJy half2_nJy partial_aperture_nJy lost_fraction",
        (values(k, r) for k, r in sorted(frames.items())),
    )


def output(dest, stage, rows, data):
    if stage == "red":
        for tag in ("visits", "field", "injections"):
            (dest / (tag + ".csv")).write_bytes(red(rows, data, tag))
    if stage in ("detectors", "visible"):
        exposures(dest / (stage + ".csv"), rows[stage]["frames"])
    if stage == "colors":
        write(
            dest / "colors.csv",
            "root date filter exposure_s gain profile_stars raw_fit_nJy "
            "fit_nJy fit_low_nJy fit_high_nJy ap08_nJy ap12_nJy ap16_nJy",
            (
                [
                    v["root"],
                    v["date"],
                    band,
                    v["exposure"],
                    v["gain"],
                    v["profile_stars"],
                    v["raw_fit"],
                    v["fit"],
                    min(v["variants"].values()),
                    max(v["variants"].values()),
                    *v["aperture"],
                ]
                for band, q in rows["color"]["bands"].items()
                for v in q["rows"]
            ),
        )
    if stage == "infrared":
        write(
            dest / "infrared.csv",
            "registration filter date profile_radius profile_convention "
            "profile_nJy grid_high grid_total ap08_nJy ap12_nJy ap16_nJy",
            (
                [
                    k,
                    r["filter"],
                    r["date"],
                    q["fit_radius"],
                    q["profile_aperture"],
                    q["amplitude"],
                    q["checks"]["model"]["empirical"]["high"],
                    q["checks"]["model"]["empirical"]["n"],
                    *r["aperture"],
                ]
                for k, q in rows["webb"].items()
                for r in [rows["webbgeom"]["frames"][k]]
            ),
        )
    if stage == "cadence":
        write(
            dest / "cadence.csv",
            "root date mjd position_angle_deg group exposure_s gain profile_stars "
            "fit_nJy ap12_nJy ap_census_raw_nJy field_census_nJy",
            (
                [
                    q["root"],
                    q["date"],
                    q["mjd"],
                    q["angle"],
                    q["group"],
                    q["seconds"],
                    q["gain"],
                    q["profile_stars"],
                    q["fit"],
                    q["aperture"],
                    q["census"],
                    q["published"],
                ]
                for q in rows["cadence"]["visits"]
            ),
        )
