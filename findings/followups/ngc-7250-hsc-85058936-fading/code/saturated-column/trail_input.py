"""Read a pinned table and two unresampled HST exposures. HTTP is read-only."""

import csv
from datetime import datetime, timezone
from hashlib import sha256
import io
import json
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import urlsplit
from urllib.request import build_opener, HTTPRedirectHandler, Request
import warnings

from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
import numpy as np

HERE = Path(__file__).resolve().parent
CENSUS = (
    "https://raw.githubusercontent.com/macrogrants/skydex/main/findings/followups/"
    "ngc-7250-hsc-85058936-fading/code/field-census-control/sources.csv"
)
PIN = "6b6af243a200d8f5729ef7b9c9516facd81dedc30c7488ca0f6420ce43ecca0a"
BASE = "https://stpubdata.s3.amazonaws.com/hst/public/icuq/"
ROOTS = ("icuq03ksq", "icuq03kvq")
# The byte windows contain only the seven headers, in FITS order.
HEADERS = [
    (0, 25920),
    (25920, 20160),
    (33649920, 5760),
    (67259520, 5760),
    (84067200, 20160),
    (117691200, 5760),
    (151300800, 5760),
]
FILES = {
    ROOTS[0]: (
        "6599f5e7a735ddc7fc9378e27e865910",
        "c4887d63674e82fdc330331cfb0244ae7fec64393be3b6dee0d24b2b32b9c544",
    ),
    ROOTS[1]: (
        "acedc97f4e68a87f50f676fa711c6c75",
        "306131518a84d3205bb84b4875dd605915b3924a6f89ace9836d2fadfec0ab90",
    ),
}


def require(test, detail):
    if not test:
        raise ValueError(detail)


def digest(b):
    return sha256(b).hexdigest()


def utc():
    return datetime.now(timezone.utc).isoformat()


class Fixed(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        raise ValueError(f"redirect {code} to {urlsplit(newurl).hostname} declined")


def catalogue(local=None):
    if local is None:
        with build_opener(Fixed).open(CENSUS, timeout=40) as r:
            require(
                r.geturl() == CENSUS and r.status == 200, "catalogue request failed"
            )
            blob = r.read(71964)
    else:
        blob = Path(local).read_bytes()
    require(digest(blob) == PIN and len(blob) == 71963, "field census changed")
    rows = list(csv.DictReader(io.StringIO(blob.decode("utf-8"))))
    keys = {(row["selected"], row["id"]) for row in rows}
    require(len(rows) == len(keys) == 1289, "missing or duplicate rows")
    (p,) = [r for r in rows if r["id"] == "34989" and r["selected"] == "late"]
    require(
        [p[k] for k in ("early", "oct2015", "late")] == ["322", "22705", "247"],
        "census row changed",
    )
    return rows


class Detector:
    def __init__(self, name, logs, saved_headers=None):
        self.name = name
        etag, expected = FILES[name]
        self.url = f"{BASE}{name}/{name}_flc.fits"
        self.etag = '"' + etag + '"'
        self.log = dict(
            name=name, url=self.url, etag=self.etag, length=169263360, requests=[]
        )
        logs.append(self.log)
        if saved_headers is None:
            raw = b"".join(self.read(i, n) for i, n in HEADERS)
        else:
            raw = saved_headers
        require(digest(raw) == expected, "changed FITS headers")
        stream = io.BytesIO(raw)
        headers = []
        for _, n in HEADERS:
            block = io.BytesIO(stream.read(n))
            headers.append(fits.Header.fromfile(block))
            require(block.tell() == n, "header boundary changed")
        primary = headers[0]
        require(
            primary["INSTRUME"] == "WFC3"
            and primary["DETECTOR"] == "UVIS"
            and primary["FILTER"] == "F814W"
            and primary["PROPOSID"] == 14149
            and primary["DATE-OBS"] == "2015-10-11"
            and primary["EXPTIME"] == 390
            and primary["ROOTNAME"].strip().lower() == name,
            "not the requested visit",
        )
        self.headers = headers
        self.info = dict(
            product=self.url,
            etag=self.etag,
            headers=expected,
            mjd=float(primary["EXPSTART"]),
            duration=primary["EXPTIME"],
        )
        for i, chip in ((1, 2), (4, 1)):
            require(
                headers[i]["CCDCHIP"] == chip
                and headers[i]["BUNIT"].strip() == "ELECTRONS",
                "unexpected chip or units",
            )
            for j, kind in enumerate(("SCI", "ERR", "DQ")):
                h = headers[i + j]
                require(
                    (h["NAXIS1"], h["NAXIS2"]) == (4096, 2051)
                    and h["EXTNAME"] == kind
                    and h["BITPIX"] == (-32 if kind != "DQ" else 16)
                    and h.get("BZERO", 0) == 0
                    and h.get("BSCALE", 1) == 1,
                    "unexpected image plane",
                )

    def read(self, start, n):
        require(
            0 < n <= 8 * 1024**2 and start >= 0 and start + n <= self.log["length"],
            "invalid read",
        )
        end = start + n - 1
        req = Request(
            self.url,
            headers={
                "If-Match": self.etag,
                "Accept-Encoding": "identity",
                "Range": f"bytes={start}-{end}",
                "User-Agent": "UVIS-Census/1.0",
            },
        )
        entry = dict(offset=start, length=n, utc=utc())
        self.log["requests"].append(entry)
        try:
            with build_opener(Fixed).open(req, timeout=45) as r:
                entry["status"] = r.status
                require(
                    r.geturl() == self.url and r.status == 206,
                    "partial response required",
                )
                require(r.headers["ETag"] == self.etag, "object changed")
                require(
                    r.headers["Content-Range"] == f"bytes {start}-{end}/169263360",
                    "unexpected range",
                )
                body = r.read(n + 1)
                require(len(body) == n, "response interrupted")
                entry["sha256"] = digest(body)
                return body
        except HTTPError as error:
            entry.update(
                status=error.code,
                retry_after=error.headers.get("Retry-After"),
                policy=error.headers.get("cowboy-web-error"),
            )
            raise
        finally:
            entry["end_utc"] = utc()

    def coordinates(self, chip):
        h = self.headers[{1: 4, 2: 1}[chip]].copy()
        # Keep SIP. No external distortion arrays are read in this check.
        for k in list(h):
            if k.startswith(("CPDIS", "D2IM", "DP1", "DP2", "DET2IM")):
                del h[k]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", FITSFixedWarning)
            return WCS(h)

    def plane(self, chip, quality):
        i = {1: 4, 2: 1}[chip] + (2 if quality else 0)
        start = sum(HEADERS[i])
        a = np.empty((2051, 4096), dtype=">u2" if quality else ">f4")
        dst = memoryview(a).cast("B")
        state = sha256()
        step = 8 * 1024**2
        for offset in range(0, len(dst), step):
            data = self.read(start + offset, min(step, len(dst) - offset))
            state.update(data)
            dst[offset : offset + len(data)] = data
        key = f"{self.name}-{chip}-" + ("dq" if quality else "sci")
        require(
            state.hexdigest() == json.loads((HERE / "planes.json").read_text())[key],
            f"{key} differs from the recorded plane",
        )
        return a
