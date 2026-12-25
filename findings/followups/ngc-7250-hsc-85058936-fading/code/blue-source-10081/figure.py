"""The same stretch for all three F814W epochs."""

import io
from PIL import Image
from science_chart import Page, INK, MUTED, LINE

COOL = "#006864"
WARM = "#AA3C0D"
GOLD = "#FFBC63"
CYAN = "#59EBF2"
YEARS = ("2013", "2015", "2023")


def photo(rows):
    im = Image.new("RGB", (101, 101))

    def rgb(x):
        # A shared linear scale with 64 luminance levels.
        t = round(63 * min(1, max(0, (x + 12) / 52))) / 63
        return (int(9 + 245 * t), int(18 + 236 * t), int(29 + 224 * t))

    im.putdata([rgb(x) for r in rows for x in r])
    return im.resize((303, 303), Image.Resampling.NEAREST)


def create(epochs, models, meta, panels):
    page = Page(
        "Why the 2023 aperture reads almost zero",
        "NGC 7250   /   Field source 10081   /   Hubble F814W   /   Fixed at the 2013 peak",
        1432,
        1116,
    )
    pen = page.pen
    for i, (x, name, chip, n) in enumerate(
        zip((50, 412, 774), YEARS, ("WFC3", "WFC3", "ACS"), (3, 1, 4), strict=True)
    ):
        page.text(x, 174, name, 26, bold=True)
        page.text(
            x + 303,
            174,
            f"{chip}  /  {n} visit" + ("s" if n > 1 else ""),
            19,
            MUTED,
            "rm",
        )
        page.image.paste(photo(panels[i]), (x, 206))
        cx, cy = x + 151, 357
        for r, c in [(0.12, CYAN), (0.35, GOLD), (0.60, GOLD)]:
            rad = round(3 * r / 0.016)
            box = (cx - rad, cy - rad, cx + rad, cy + rad)
            pen.ellipse(box, outline="#0D2232", width=3)
            for a in range(0, 360, 12):
                pen.arc(box, a, a + (9 if r == 0.12 else 7), fill=c, width=2)
        page.line(x + 13, 488, x + 88, 488, "#0D2232", 6)
        page.line(x + 13, 488, x + 88, 488, "white", 3)
    page.text(1120, 181, "Same stretch", 23, bold=True)
    page.text(1120, 216, "North up, east left", 19, MUTED)
    page.text(1120, 248, 'Bar = 0.40"', 19, MUTED)
    for i in range(220):
        t = i / 219
        page.line(
            1120 + i,
            279,
            1120 + i,
            302,
            (int(9 + 245 * t), int(18 + 236 * t), int(29 + 224 * t)),
            1,
        )
    page.text(1120, 323, "-12", 17, MUTED)
    page.text(1340, 323, "+40", 17, MUTED, "rm")
    page.text(1120, 354, 'nJy per 0.04" square', 19, MUTED)
    page.text(1120, 384, "above the ring level", 19, MUTED)
    for i, (color, legend) in enumerate(
        ((CYAN, '0.12" aperture'), (GOLD, '0.35-0.60" sky'))
    ):
        y = 437 + i * 43
        pen.rectangle((1120, y - 12, 1144, y + 12), fill="#132C3A")
        pen.ellipse((1124, y - 8, 1140, y + 8), outline=color, width=2)
        page.text(1158, y, legend, 19)
    page.line(44, 548, 1388, 548)
    page.text(46, 593, "Two measures of brightness", 26, bold=True)
    page.text(775, 593, "Inside the 2023 aperture", 26, bold=True)
    page.mark(59, 640, 7, COOL)
    page.text(79, 640, "Local profile fit", 20, COOL)
    page.mark(268, 640, 7, WARM, "square")
    page.text(289, 640, "Aperture", 20, WARM)
    page.text(692, 640, "nJy", 20, MUTED, "rm")
    page.text(775, 640, "Mean of four visits, in nJy", 20, MUTED)
    xs = [162, 376, 589]
    ycoord = lambda value: 910 - value * 0.267
    for level in range(0, 1000, 200):
        y = ycoord(level)
        page.line(
            106, y, 689, y, "#7592A1" if level == 0 else LINE, 2 if level == 0 else 1
        )
        page.text(94, y, level, 17, MUTED, "rm")
    for j, shade in enumerate((COOL, WARM)):
        values = [
            epochs[k]["fit"] if j == 0 else epochs[k]["rings"][2] for k in meta["order"]
        ]
        pts = [(x, ycoord(v)) for x, v in zip(xs, values, strict=True)]
        pen.line(pts, fill=shade, width=3)
        for i, ((x, y), v) in enumerate(zip(pts, values, strict=True)):
            if j == 0:
                trial = models[meta["order"][i]].values()
                top, bot = ycoord(max(trial)), ycoord(min(trial))
                page.line(x, top, x, bot, shade, 2)
                for h in (top, bot):
                    page.line(x - 7, h, x + 7, h, shade, 2)
            page.mark(x, y, 7, shade, "square" if j else "o")
            page.text(
                x + (16 if not j else -14),
                y + (-12 if not j else 20),
                f"{v:.0f}",
                19,
                shade,
                "lm" if not j else "rm",
                bold=True,
            )
    for x, yr in zip(xs, YEARS, strict=True):
        page.text(x, 972, yr, 20, INK, "mm")
    page.line(735, 582, 735, 978)
    late = epochs["late"]
    pieces = [
        ("Compact profile", late["profile"], COOL),
        ("Local sky minus ring", late["background"], WARM),
        ("Remaining pixels", late["residual"], WARM),
        ("Measured aperture", late["rings"][2], INK),
    ]
    assert abs(sum(term for _, term, _ in pieces[:3]) - pieces[-1][1]) < 0.00001
    zero = 1155
    for i, (label, val, shade) in enumerate(pieces):
        y = 706 + i * 75
        if i == 3:
            page.line(775, y - 41, 1387, y - 41)
        page.text(775, y, label, 20, INK, bold=(i == 3))
        end = zero + val * 0.75
        pen.rectangle((min(zero, end), y - 12, max(zero, end), y + 12), fill=shade)
        page.line(zero, y - 21, zero, y + 21, MUTED, 2)
        page.text(1386, y, f"{val:+.1f}", 22, shade, "rm", True)
    page.line(44, 1013, 1388, 1013)
    page.text(
        44,
        1048,
        'Whiskers span nine models per epoch. The green points use a tilted background fitted within a 0.22" radius.',
        20,
    )
    page.text(
        44,
        1084,
        "All measurements use native pixels. The images above are aligned for display. A coincident peak could include other stars.",
        20,
        MUTED,
    )
    buf = io.BytesIO()
    image = page.image.quantize(
        256, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE
    )
    image.save(buf, format="PNG", optimize=True)
    raw = buf.getvalue()
    assert len(raw) <= 150000, len(raw)
    return raw
