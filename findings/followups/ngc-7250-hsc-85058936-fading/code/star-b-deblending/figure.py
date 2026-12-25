"""Render the real cutouts and signed fitted measurements with Pillow."""

from functools import lru_cache
import io
from pathlib import Path
import json
import numpy as np
from PIL import Image, ImageDraw, ImageFont

INK = "#152B3B"
MUTED = "#456170"
TEAL = "#086B6D"
PAPER = "#FDFDFB"
AMBER = "#F7B74A"
CYAN = "#75DEF4"
TILE = 371
GAP = 24
MARGIN = 46
WIDTH = 2 * MARGIN + 3 * TILE + 2 * GAP


def tile(values, i):
    # Input offsets increase to the east and north. Display east at left,
    # north at top, with each 25 mas grid sample a 7 by 7 square.
    z = np.asarray(values)[::-1, ::-1]
    if i in (3, 4):
        t = np.arcsinh(z / 1.15) / 2.2
        rgb = np.stack(
            [
                np.interp(t, [-1, -0.4, 0, 0.4, 1], h)
                for h in (
                    (129, 58, 21, 187, 255),
                    (232, 150, 33, 111, 242),
                    (255, 202, 49, 46, 185),
                )
            ],
            axis=2,
        )
    else:
        t = np.arcsinh(z / (10.0 if i == 5 else 3.0))
        rgb = np.stack(
            [
                np.interp(t, [-1.15, 0, 0.85, 2.35], h)
                for h in ((7, 51, 138, 255), (15, 64, 151, 254), (28, 81, 164, 237))
            ],
            axis=2,
        )
    return Image.fromarray(np.rint(rgb).astype("uint8")).resize(
        (TILE, TILE), Image.Resampling.NEAREST
    )


def render(data, path):
    img = Image.new("RGB", (WIDTH, 1516), PAPER)
    draw = ImageDraw.Draw(img)

    @lru_cache(maxsize=None)
    def font(size):
        return ImageFont.load_default(size=size)

    def text(x, y, s, size=22, color=INK, anchor="lm", thick=0):
        draw.text(
            (x, y),
            s,
            font=font(size),
            fill=color,
            anchor=anchor,
            stroke_width=thick,
            stroke_fill=color,
        )

    def rule(x, y, u, v, color, width=2):
        draw.line((x, y, u, v), fill=color, width=width)

    text(MARGIN, 43, "NGC 7250     /     COMPARISON STAR B", 20, TEAL, thick=1)
    text(
        WIDTH - MARGIN,
        43,
        "North up    /    East left    /    1.33 arcsec per panel",
        20,
        MUTED,
        "rm",
    )
    text(MARGIN, 98, "Did the same source brighten again?", 44, INK, thick=1)
    text(
        MARGIN,
        147,
        "Hubble F814W images use one brightness scale. Edge marks point to the published position of B.",
        22,
        MUTED,
    )
    titles = [
        "2013    WFC3",
        "2015    WFC3",
        "2023    ACS",
        "2013 minus 2015",
        "2023 minus 2015",
        "2022    Webb F115W",
    ]
    rows = data["table"]["rows"]
    center = data["table"]["webb"]["scene_mas"]
    scale = TILE / (53 * data["step"])
    for i, z in enumerate(data["panels"]):
        x = MARGIN + (i % 3) * (TILE + GAP)
        y = 223 if i < 3 else 664
        mid = TILE // 2
        text(x, y - 27, titles[i], 25, INK, thick=1)
        if i < 3:
            n = [3, 1, 4][i]
            text(x + TILE, y - 27, str(n) + (" visit" if n == 1 else " visits"), 20, MUTED, "rm")
        img.paste(tile(z, i), (x, y))
        for direction in (-1, 1):
            a, b = direction * (mid - 5), direction * (mid - 24)
            rule(x + mid + a, y + mid, x + mid + b, y + mid, "#112135", 6)
            rule(x + mid, y + mid + a, x + mid, y + mid + b, "#112135", 6)
            rule(x + mid + a, y + mid, x + mid + b, y + mid, "white", 3)
            rule(x + mid, y + mid + a, x + mid, y + mid + b, "white", 3)
        if i == 0:
            rule(x + 21, y + TILE - 24, x + 21 + int(round(0.25 * scale)), y + TILE - 24, INK, 9)
            rule(
                x + 21,
                y + TILE - 24,
                x + 21 + int(round(0.25 * scale)),
                y + TILE - 24,
                "white",
                5,
            )
            draw.text(
                (x + 19, y + TILE - 45),
                '0.25"',
                font=font(18),
                fill="white",
                anchor="lm",
                stroke_fill=INK,
                stroke_width=2,
            )
        if i == 5:
            # Label peaks without covering the crowded central pixels.
            for k, ((dx, dy), word, (u, v)) in enumerate(
                zip(center, ("Central", "South", "East"), ((50, -87), (60, 83), (-76, 61)))
            ):
                a, b = x + mid - dx / 1000 * scale, y + mid - dy / 1000 * scale
                color = CYAN if k == 0 else AMBER
                r = np.hypot(u, v)
                rule(a + 11 * u / r, b + 11 * v / r, a + u, b + v, color, 2)
                draw.ellipse((a - 8, b - 8, a + 8, b + 8), outline=color, width=2)
                draw.text(
                    (a + u + (5 if u > 0 else -5), b + v),
                    word,
                    font=font(18),
                    fill=color,
                    anchor="lm" if u > 0 else "rm",
                    stroke_fill=INK,
                    stroke_width=2,
                )

    text(MARGIN, 1071, "Matched differences", 20, INK, thick=1)
    for x, color, label in [(273, "#A16515", "positive"), (425, "#367CA5", "negative")]:
        draw.rectangle((x, 1062, x + 18, 1080), fill=color)
        text(x + 26, 1071, label, 20, MUTED)
    text(
        WIDTH - MARGIN,
        1071,
        "Webb marks positions only. Its brightness scale is separate.",
        20,
        MUTED,
        "rm",
    )
    rule(MARGIN, 1106, WIDTH - MARGIN, 1106, "#C0CED2")
    text(MARGIN, 1150, "Central component in F814W", 30, INK, thick=1)
    text(WIDTH - MARGIN, 1150, 'Signed flux in nJy on a 0.12" aperture scale', 22, MUTED, "rm")
    flux = np.array([r["fitted"][0] for r in rows])
    xx = [179, 285, 391, 572, 784, 893, 1002, 1111]

    def ordinate(v):
        return round(1390 - 0.56 * v)

    for v in (0, 100, 200, 300):
        y = ordinate(v)
        text(105, y, str(v), 19, MUTED, "rm")
        rule(124, y, WIDTH - MARGIN, y, "#A6BCC5" if v == 0 else "#DCE4E8", 2)
    for x in (478, 669):
        rule(x, 1197, x, 1480, "#CBD9DE", 2)
    color = ["#155E76"] * 3 + ["#A45B23"] + ["#007366"] * 4
    for k, (x, value, row) in enumerate(zip(xx, flux, rows)):
        y = ordinate(value)
        draw.ellipse((x - 9, y - 9, x + 9, y + 9), fill=color[k], outline=PAPER, width=2)
        text(x, y - 28, f"{value:.1f}", 20, color[k], "mm", 1)
        text(x, 1420, row["date"][5:].replace("-", "/"), 18, MUTED, "mm")
    for a, b in [(0, 3), (3, 4), (4, 8)]:
        x = (xx[a] + xx[b - 1]) // 2
        text(x, 1466, rows[a]["date"][:4], 23, INK, "mm", 1)
    text(WIDTH - MARGIN, 1495, "Visits in time order. Spacing is schematic.", 17, MUTED, "rm")
    # Skydex allows 150 KiB. Palette reduction changes only the display.
    for n in (192, 144, 112, 88, 64, 48):
        packed = io.BytesIO()
        img.quantize(n, dither=Image.Dither.NONE).save(packed, format="PNG", optimize=True)
        if packed.tell() <= 150 * 1024:
            Path(path).write_bytes(packed.getvalue())
            return
    raise ValueError("Figure exceeds the Skydex asset limit")


if __name__ == "__main__":
    import sys

    render(json.loads(Path(sys.argv[1]).read_text()), sys.argv[2])
