"""Make the diagnostic figure directly from the calibrated detector arrays."""

import base64
from functools import lru_cache
import io
import math
from PIL import Image, ImageDraw, ImageFont

INK = "#112F40"
MUTE = "#465F71"
LINE = "#C9D6D8"
TEAL = "#006B64"
PAPER = "#FCFCF8"
ORANGE = "#C25325"
FLAG = "#F09052"
RING = "#50FFD0"


def capture(sci, dq, q, summary):
    import numpy as np

    cx, cy = q["centre"]
    c, y = summary["pixel"]
    require = 0 <= y < 1080 and math.dist((cx, cy), (c, y)) < 9
    if not require:
        raise ValueError("aperture outside plot window")

    def cut(x0, y0, w, h, bin_size):
        plane = sci[y0 : y0 + h, x0 : x0 + w].astype(float)
        sat = (dq[y0 : y0 + h, x0 : x0 + w] & 256) != 0
        if bin_size == 2:
            plane = np.nanmean(plane.reshape(h // 2, 2, w // 2, 2), axis=(1, 3))
            sat = sat.reshape(h // 2, 2, w // 2, 2).any(axis=(1, 3))
        z = np.arcsinh(np.maximum(0, np.nan_to_num(plane, nan=0)) / 25.0)
        grey = np.rint(254 * np.clip(z / np.arcsinh(90000 / 25.0), 0, 1)).astype(
            np.uint8
        )
        grey[sat] = 255
        return dict(
            x=x0,
            y=y0,
            step=bin_size,
            w=grey.shape[1],
            h=grey.shape[0],
            pixels=base64.b64encode(grey[::-1].tobytes()).decode("ascii"),
        )

    return dict(
        full=cut(c - 128, 0, 256, 1080, 2),
        close=cut(round(cx) - 8, round(cy) - 8, 17, 17, 1),
    )


def stamp(grid):
    base = Image.new("P", (grid["w"], grid["h"]))
    pixels = base64.b64decode(grid["pixels"], validate=True)
    table = []
    for i in range(255):
        u = i / 254
        table.extend(
            [round(a + (b - a) * u) for a, b in zip((10, 23, 40), (249, 252, 255))]
        )
    table.extend(bytes.fromhex(FLAG[1:]))
    base.putpalette(table)
    base.frombytes(pixels)
    return base.convert("RGB")


@lru_cache(None)
def font(n):
    return ImageFont.load_default(size=n)


def render(product, panels):
    canvas = Image.new("RGB", (1552, 936), PAPER)
    pen = ImageDraw.Draw(canvas)
    keys = sorted(product["views"])
    rows = [product["views"][k] for k in keys]

    def say(x, y, txt, size=21, color=INK, anchor="lm", strong=False):
        face = font(size)
        box = pen.textbbox(
            (x, y), txt, font=face, anchor=anchor, stroke_width=int(strong)
        )
        if box[0] < 0 or box[2] > 1552:
            raise ValueError("caption extends outside figure")
        pen.text(
            (x, y), txt, fill=color, font=face, anchor=anchor, stroke_width=int(strong)
        )

    def line(x, y, u, v, color=LINE, width=2):
        pen.line((x, y, u, v), fill=color, width=width)

    say(
        46,
        41,
        "NGC 7250   /   Hubble WFC3 UVIS   /   F814W   /   11 October 2015",
        21,
        TEAL,
        strong=True,
    )
    say(
        46,
        96,
        "A saturated column reaches the aperture of census entry 34989",
        39,
        strong=True,
    )
    line(46, 143, 1506, 143)
    say(46, 182, "From the detector edge", 23, strong=True)
    say(442, 182, "At the catalogue position", 23, strong=True)
    say(1065, 182, "Inside 0.12 arcsec", 23, strong=True)
    line(405, 175, 405, 815)
    for i, (d, view, name) in enumerate(zip(rows, panels, keys, strict=True)):
        a = d["references"]["P"]
        c = d["column"]
        px, py = a["centre"]
        gx = 47 + i * 177
        gy = 263
        say(gx, 229, name, 19, MUTE)
        canvas.paste(stamp(view["full"]), (gx, gy))
        for k, label in ((py, "P"), (c["row"], "G")):
            y = gy + 539.5 - (k + 0.5) / 2
            line(gx + 92, y, gx + 137, y, RING if label == "P" else "#F5C768", 2)
            say(gx + 142, y, label, 17, TEAL if label == "P" else ORANGE, strong=True)
        line(gx + 10, gy + 528, gx + 10, gy + 465, "white", 3)
        say(gx + 19, gy + 492, "5 arcsec", 16, "white")
        box = view["close"]
        left = 442 + 302 * i
        top = 263
        pixels = 15
        side = 17 * pixels
        detail = stamp(box).resize((side, side), Image.Resampling.NEAREST)
        say(left, 229, name + "    /    390 s", 19, MUTE)
        canvas.paste(detail, (left, top))
        # Transform a sky circle to a true detector ellipse using the local Jacobian.
        (u, v), (w, q) = a["jac"]
        points = []
        for t in range(361):
            x = 0.12 * math.cos(math.radians(t))
            y = 0.12 * math.sin(math.radians(t))
            dx, dy = (x * q - y * w) / (u * q - v * w), (u * y - v * x) / (
                u * q - v * w
            )
            points.append(
                (
                    left + (px + dx - box["x"] + 0.5) * pixels - 0.5,
                    top + (box["h"] - 0.5 - py - dy + box["y"]) * pixels - 0.5,
                )
            )
        pen.line(points, fill=RING, width=3)
        m = a["nominal"]["120"]
        fraction = 100 * m["peak_column_e"] / m["electrons"]
        say(
            left,
            551,
            f"{fraction:.1f}% in column {c['pixel'][0]}",
            20,
            TEAL,
            strong=True,
        )
    x = 1065
    for x1, t in [(x, "Measure"), (1359, "First"), (1505, "Second")]:
        say(x1, 229, t, 19, MUTE, "lm" if x1 == x else "rm")
    line(x, 254, 1505, 254)
    for i, (title, fn) in enumerate(
        (
            ("Signed e-", lambda r: f'{r["electrons"]:,.0f}'),
            ("Flagged area", lambda r: f'{100*r["sat_area"]:.2f}%'),
            ("Flagged light", lambda r: f'{100*r["saturated_e"]/r["electrons"]:.1f}%'),
            ("Flagged pixels", lambda r: str(r["sat_pixels"])),
        )
    ):
        y = 288 + 48 * i
        say(x, y, title, 20)
        for u, d in zip((1359, 1505), rows):
            say(u, y, fn(d["references"]["P"]["nominal"]["120"]), 21, TEAL, "rm", True)
    line(x, 469, 1505, 469)
    say(x, 501, "Flagged here means saturation bit 256.", 18, MUTE)
    say(x, 535, "Light includes fractional boundary pixels.", 18, MUTE)
    line(442, 591, 1505, 591)
    say(
        442,
        635,
        "One continuous run of saturated pixels in each exposure",
        24,
        strong=True,
    )
    lo, hi = 558, 1490

    def axis(y):
        return lo + (hi - lo) * y / 1080

    for i, d in enumerate(rows):
        c = d["column"]
        y = 698 + i * 52
        say(442, y, ("First", "Second")[i], 20, MUTE)
        line(lo, y, hi, y, LINE, 12)
        line(axis(c["runs_sat"][0]), y, axis(c["runs_sat"][1] + 1), y, FLAG, 12)
        for a, t in ((c["row"], "G"), (d["references"]["P"]["centre"][1], "P")):
            line(axis(a), y - 13, axis(a), y + 13, TEAL if t == "P" else INK, 4)
            if i == 0:
                say(axis(a), y - 25, t, 17, TEAL if t == "P" else INK, "mm", True)
        say(axis(160), y, str(c["runs_sat"][2]) + " rows", 17, INK, "mm", True)
    for t in (0, 200, 400, 600, 800, 1000):
        line(axis(t), 768, axis(t), 777)
        say(axis(t), 798, str(t), 17, MUTE, "mm")
    say(1504, 798, "row", 17, MUTE, "rm")
    line(46, 841, 1506, 841)
    say(
        46,
        872,
        "P   Census position with the aperture in green.     G   Brightest neighbouring row near Gaia DR3 1957256114785063936.",
        19,
        INK,
    )
    say(
        46,
        907,
        "Detector rows increase upward in each image. Orange marks saturation. Left panels use 2 x 2 bins. Insets show 17 x 17 native pixels.",
        18,
        MUTE,
    )
    for count in (128, 96, 64, 48, 32, 24):
        out = io.BytesIO()
        canvas.quantize(
            count, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE
        ).save(out, "PNG", optimize=True)
        if len(out.getvalue()) <= 149000:
            return out.getvalue()
    raise ValueError("figure above 149 kB")
