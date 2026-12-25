"""Recover the pinned public FITS cutouts, or audit each byte of a staged copy.

Request only the headers and the rows crossing each box. The hash of an HTTP
span covers the unused parts of the rows too. Persist just the rectangle
and its metadata, verifying their hashes again on offline replay.
"""

import hashlib
import io
import json
from pathlib import Path
import re
import time
import urllib.parse
import urllib.request

from astropy.io import fits

from photometry import BASE, VISITS, WEBB, header_info, regions
from exposures import plan_chip, visit_inputs

MANIFEST = json.loads(Path(__file__).with_name("archive.json").read_text())
PREFIXES = (
    "https://stpubdata.s3.amazonaws.com/hst/public/",
    "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast%3AJWST%2Fproduct%2Fjw01995-o014_t014_nircam_clear-",
)
MAX_BYTES = 22 * 1024**2
TRANSFERS = []


def require(value, message):
    if not value:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


class ExactObject(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        raise ValueError("archive redirected a pinned product")


def byterange(plan, first, size):
    url, etag = plan["url"], plan["etag"]
    require(
        url.startswith(PREFIXES) and 0 < size <= MAX_BYTES and first >= 0,
        "unexpected archive request",
    )
    last = first + size - 1
    headers = {
        "Range": f"bytes={first}-{last}",
        "If-Match": etag,
        "User-Agent": "Skydex-NGC7250/1.0",
        "Accept-Encoding": "identity",
    }
    request = urllib.request.Request(url, headers=headers)
    client = urllib.request.build_opener(ExactObject())
    started = time.monotonic()
    for attempt in range(3):
        try:
            with client.open(request, timeout=60) as response:
                require(
                    response.status == 206 and response.headers.get("ETag") == etag,
                    f"{url}: expected HTTP 206 and matching ETag",
                )
                interval = re.fullmatch(
                    r"bytes (\d+)-(\d+)/(\d+)", response.headers.get("Content-Range", "")
                )
                require(
                    interval
                    and int(interval[1]) == first
                    and int(interval[2]) == last
                    and int(interval[3]) > last,
                    f"{url}: unexpected Content-Range",
                )
                data = response.read(size + 1)
                require(len(data) == size, f"{url}: truncated response")
                TRANSFERS.append(
                    (
                        urllib.parse.urlsplit(url).hostname,
                        size,
                        attempt + 1,
                        time.monotonic() - started,
                    )
                )
                return data
        except OSError as exc:
            if attempt == 2 or getattr(exc, "code", None) in (400, 401, 403, 404, 412, 416):
                raise
            time.sleep(2**attempt)


def checked(path, expected, fetch, offline):
    if path.is_file():
        data = path.read_bytes()
    else:
        if offline:
            raise FileNotFoundError(path)
        data = fetch()
        require(digest(data) == expected, f"{path.name}: archive bytes changed")
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    require(digest(data) == expected, f"{path.name}: corrupt cached file")
    return data


def metadata(path, fields, offline):
    if path.is_file():
        current = json.loads(path.read_text())
        require(
            all(current.get(k) == v for k, v in fields.items()),
            f"{path.name}: unexpected metadata",
        )
    else:
        if offline:
            raise FileNotFoundError(path)
        path.write_text(json.dumps(fields, indent=2) + "\n")


def plane(row, path, offset, nx, box, width, offline):
    x0, y0, x1, y1 = box
    start = offset + (y0 * nx + x0) * width
    pitch = nx * width
    n = (x1 - x0) * width
    size = (y1 - y0 - 1) * pitch + n
    matching = [sha for p, k, sha in row["ranges"] if p == start and k == size]
    require(len(matching) == 1, f"{path.name}: missing or ambiguous span")

    def fetch():
        raw = byterange(row["plan"], start, size)
        require(digest(raw) == matching[0], f"{path.name}: span checksum")
        return b"".join(raw[k : k + n] for k in range(0, size, pitch))

    data = checked(path, row["files"][path.name], fetch, offline)
    require(len(data) == n * (y1 - y0), f"{path.name}: pixel count")


def visit(root, field, offline):
    row = MANIFEST["stamps"][root]
    plan = row["plan"]
    path = BASE / "headers" / ("head-" + root + ".raw")
    hdr = checked(path, plan["sha"], lambda: byterange(plan, 0, row["header_bytes"]), offline)
    if field is None:
        return
    meta = dict(url=plan["url"], etag=plan["etag"], sha256=plan["sha"])
    metadata(path.with_suffix(".json"), meta, offline)
    check = regions(*header_info(hdr, meta), root)
    require(all(check[k] == plan[k] for k in check), f"{root}: WCS cutout or header changed")
    dest = BASE / "stamps"
    wh = dest / (root + ".whdr")

    def second():
        raw = byterange(plan, plan["weight_header"], 23040)
        stream = io.BytesIO(raw)
        fits.Header.fromfile(stream)
        return raw[: stream.tell()]

    raw = checked(wh, row["files"][wh.name], second, offline)
    weight = fits.Header.fromfile(io.BytesIO(raw))
    ext = "ERR" if root in WEBB else "WHT"
    require(
        [weight[k] for k in ("EXTNAME", "BITPIX", "NAXIS1", "NAXIS2")]
        == [ext, -32, plan["nx"], plan["ny"]],
        f"{root}: wrong weight plane",
    )
    for name, offset in (("sci", plan["sci"]), (ext.lower(), plan["weight_header"] + len(raw))):
        plane(
            row,
            dest / f"{root}.{field}.{name}",
            offset,
            plan["nx"],
            plan["boxes"][field],
            4,
            offline,
        )
    metadata(dest / (root + ".json"), dict(plan=plan, files=row["files"]), offline)


def chip(root, parent, offline):
    row = MANIFEST["chips"][root]
    plan = row["plan"]
    head = BASE / "detheaders" / (root + ".hdr")

    def headers():
        return b"".join(byterange(plan, h["start"], h["length"]) for h in row["hdus"])

    checked(head, plan["sha"], headers, offline)
    metadata(
        head.with_suffix(".json"),
        dict(url=plan["url"], etag=plan["etag"], sha256=plan["sha"], hdus=row["hdus"]),
        offline,
    )
    require(plan_chip(root, parent) == plan, f"{root}: chip, header or WCS mismatch")
    dest = BASE / "chips"
    for ext in ("sci", "err", "dq"):
        plane(
            row,
            dest / f"{root}.{ext}",
            plan[ext],
            plan["shape"][0],
            plan["box"],
            2 if ext == "dq" else 4,
            offline,
        )
    metadata(dest / (root + ".json"), dict(plan=plan, files=row["files"]), offline)


def acquire(stage, offline=False):
    require(__debug__, "Python assertions must be enabled")
    require(set(MANIFEST["stamps"]) == set(VISITS + WEBB), "wrong observation set")
    if stage == "detector":
        for root in VISITS:
            visit(root, None, offline)
        linked = visit_inputs()
        require(
            set(linked) == set(MANIFEST["chips"]) and len(linked) == 26,
            "FLC list differs from drizzle provenance",
        )
        for root, parent in linked.items():
            chip(root, parent, offline)
    elif stage == "control":
        for root in VISITS:
            visit(root, "H", offline)
    elif stage == "primary":
        for root in VISITS + WEBB:
            visit(root, "B", offline)
    else:
        raise ValueError(stage)
