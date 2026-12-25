"""Recover only the recorded public rectangles. Check all cached inputs too."""

from hashlib import sha256
import io
import json
from pathlib import Path
import re
from urllib.request import Request, HTTPRedirectHandler, build_opener

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np

import photometry as p
import exposures as e

MANIFEST = json.loads(Path(__file__).with_name("archive.json").read_text())
TRANSFERS = []
RAW = (
    "https://raw.githubusercontent.com/macrogrants/skydex/main/findings/"
    "followups/ngc-7250-hsc-85058936-fading/code/field-census-control/"
)
HUBBLE = "https://stpubdata.s3.amazonaws.com/hst/public/"
WEBB = (
    "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast%3AJWST%2F"
    "product%2Fjw01995-o014_t014_nircam_clear-"
)


def digest(data):
    return sha256(data).hexdigest()


class Fixed(HTTPRedirectHandler):
    def redirect_request(self, *args, **kwargs):
        raise ValueError("Pinned product redirected")


def read(url, size, start=None, tag=None):
    headers = {"Accept-Encoding": "identity", "User-Agent": "NGC7250-10081/1.0"}
    assert 0 < size <= 21_000_000
    if start is None:
        assert url in [RAW + name + ".csv" for name in ("inspected", "lightcurves")]
    else:
        assert start >= 0 and tag and not tag.startswith("W/")
        last = start + size - 1
        headers.update({"Range": f"bytes={start}-{last}", "If-Match": tag})
        assert url.startswith((HUBBLE, WEBB))
    req = Request(url, headers=headers)
    with build_opener(Fixed).open(req, timeout=90) as r:
        assert r.geturl() == url
        if start is None:
            assert r.status == 200
        else:
            assert r.status == 206 and r.headers.get("ETag") == tag
            interval = re.fullmatch(
                r"bytes (\d+)-(\d+)/(\d+)", r.headers["Content-Range"]
            )
            assert (
                interval
                and int(interval[1]) == start
                and int(interval[2]) == last < int(interval[3])
            )
        data = r.read(size + 1)
        assert len(data) == size
        TRANSFERS.append((url, start, size))
        return data


def checked(path, expected, fetch, offline):
    if path.is_file():
        data = path.read_bytes()
        assert digest(data) == expected, f"Checksum mismatch for {path}"
    else:
        if offline:
            raise FileNotFoundError(path)
        data = fetch()
        assert digest(data) == expected, f"Archive changed for {path}"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    return data


def metadata(path, expected, offline):
    if path.is_file():
        row = json.loads(path.read_bytes())
        for k, v in expected.items():
            assert row[k] == v, (path.name, k)
    else:
        if offline:
            raise FileNotFoundError(path)
        path.write_text(json.dumps(expected, indent=2) + "\n")


def tables(offline):
    for name, entry in MANIFEST["tables"].items():
        assert (
            name in ("inspected", "lightcurves") and entry["url"] == RAW + name + ".csv"
        )
        checked(
            p.BASE / f"field-{name}.csv.raw",
            entry["sha"],
            lambda: read(entry["url"], entry["bytes"]),
            offline,
        )


def byterange(plan, first, size):
    return read(plan["url"], size, first, plan["etag"])


def image(row, path, box, start, nx, pitch, offline):
    x, y, x1, y1 = box
    assert 0 <= x < x1 <= nx and 0 <= y < y1
    offset = start + pitch * (y * nx + x)
    stride, width = nx * pitch, (x1 - x) * pitch
    size = stride * (y1 - y - 1) + width
    (expected,) = [key for a, n, key in row["ranges"] if (a, n) == (offset, size)]

    def cutout():
        raw = byterange(row["plan"], offset, size)
        assert digest(raw) == expected
        return b"".join(raw[a : a + width] for a in range(0, size, stride))

    data = checked(path, row["files"][path.name], cutout, offline)
    assert len(data) == width * (y1 - y)


def visit(key, field, offline):
    row = MANIFEST["stamps"][key]
    plan = row["plan"]
    if key in p.WEBB:
        assert plan["url"] == WEBB + plan["filter"].lower() + "_i2d.fits"
    else:
        assert re.fullmatch("[a-z0-9]{9}", key)
        assert plan["url"] == f"{HUBBLE}{key[:4]}/{key}/{key}_drc.fits"
    src = p.BASE / "headers" / f"head-{key}.raw"
    raw = checked(
        src, plan["sha"], lambda: byterange(plan, 0, row["header_bytes"]), offline
    )
    head = dict(url=plan["url"], etag=plan["etag"], sha256=plan["sha"])
    metadata(src.with_suffix(".json"), head, offline)
    if field is None:
        return
    assert field == "B"
    a, h, pos = p.header_info(raw, head)
    assert pos == plan["sci"] and a["DATE-OBS"] == plan["date"]
    assert a.get("FILTER", a.get("FILTER2")) == plan["filter"] or (
        key not in p.WEBB and plan["filter"] in [a.get("FILTER1"), a.get("FILTER2")]
    )
    assert plan["unit"] == h["BUNIT"]
    assert (h["NAXIS1"], h["NAXIS2"]) == (plan["nx"], plan["ny"])
    assert (
        pos + (4 * plan["nx"] * plan["ny"] + 2879) // 2880 * 2880
        == plan["weight_header"]
    )
    wcs = WCS(h)
    scale = 3600 * np.sqrt(abs(np.linalg.det(wcs.pixel_scale_matrix)))
    assert abs(scale - plan["scale"]) < 0.000001
    cx, cy = wcs.all_world2pix([p.B], 0)[0]
    box = plan["boxes"]["B"]
    assert (
        min(cx - box[0], cy - box[1], box[2] - cx - 1, box[3] - cy - 1) * scale > 0.80
    )
    base = p.BASE / "stamps"
    weight = base / (key + ".whdr")
    size = plan["wht"] - plan["weight_header"]
    assert 0 < size <= 23040 and size % 2880 == 0
    block = checked(
        weight,
        row["files"][weight.name],
        lambda: byterange(plan, plan["weight_header"], size),
        offline,
    )
    q = fits.Header.fromfile(io.BytesIO(block))
    ext = "err" if key in p.WEBB else "wht"
    assert (q["EXTNAME"], q["BITPIX"], q["NAXIS1"], q["NAXIS2"]) == (
        ext.upper(),
        -32,
        plan["nx"],
        plan["ny"],
    )
    for suffix, first in (("sci", pos), (ext, plan["wht"])):
        image(row, base / f"{key}.B.{suffix}", box, first, plan["nx"], 4, offline)
    dest = base / (key + ".json")
    if dest.is_file():
        # An earlier cache may include another field or extra provenance.
        # Compare every field used by the native image reader.
        found = json.loads(dest.read_bytes())
        for k in (
            "sci",
            "nx",
            "ny",
            "weight_header",
            "scale",
            "exposure",
            "filter",
            "unit",
            "date",
            "sha",
            "url",
            "etag",
        ):
            assert found["plan"][k] == plan[k], (key, k)
        assert found["plan"]["boxes"]["B"] == box
        for name, value in row["files"].items():
            if name.endswith((".sci", ".wht", ".err")):
                assert found["files"][name] == value
        if plan["filter"] == "F350LP":
            assert all(found["plan"][k] == plan[k] for k in ("mjd", "orient"))
    else:
        metadata(dest, dict(plan=plan, files=row["files"]), offline)


def detector(key, parent, offline):
    entry = MANIFEST["chips"][key]
    q = entry["plan"]
    assert re.fullmatch("[a-z0-9]{9}", key)
    assert (
        q["visit"] == parent and q["url"] == f"{HUBBLE}{key[:4]}/{key}/{key}_flc.fits"
    )
    path = p.BASE / "detheaders" / (key + ".hdr")

    def headers():
        return b"".join(byterange(q, h["start"], h["length"]) for h in entry["hdus"])

    checked(path, q["sha"], headers, offline)
    metadata(
        path.with_suffix(".json"),
        dict(sha256=q["sha"], url=q["url"], etag=q["etag"], hdus=entry["hdus"]),
        offline,
    )
    assert q == e.plan_chip(key, parent), key
    folder = p.BASE / "chips"
    for ext in ("sci", "err", "dq"):
        image(
            entry,
            folder / f"{key}.{ext}",
            q["box"],
            q[ext],
            q["shape"][0],
            2 if ext == "dq" else 4,
            offline,
        )
    metadata(folder / (key + ".json"), dict(plan=q, files=entry["files"]), offline)


def acquire(stage, offline):
    from colors import V, I
    from cadence import ROOTS
    from vnative import NAMES

    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    tables(offline)
    first = (p.VISITS[0],)
    names = {
        "red": p.VISITS,
        "colors": I + V,
        "infrared": first + p.WEBB,
        "cadence": first + ROOTS,
        "detectors": first,
        "visible": first + V,
    }[stage]
    for name in names:
        visit(name, "B", offline)
    if stage == "detectors":
        for name in p.VISITS[1:]:
            visit(name, None, offline)
        pairs = e.visit_inputs()
        assert len(pairs) == 26
        for key, parent in pairs.items():
            detector(key, parent, offline)
    elif stage == "visible":
        with (p.BASE / "headers" / ("head-" + V[-1] + ".raw")).open("rb") as f:
            a = fits.Header.fromfile(f)
        sources = {
            v.split("_flc.fits")[0]
            for k, v in a.items()
            if k.startswith("D0")
            and k.endswith("DATA")
            and isinstance(v, str)
            and "_flc.fits" in v
        }
        assert sources == set(NAMES)
        for key in NAMES:
            detector(key, V[-1], offline)
