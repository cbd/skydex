"""Drawing primitives for the F814W figure. No sky coordinates are transformed here."""

from functools import lru_cache
import io

from PIL import Image, ImageDraw, ImageFont

INK = "#152F40"
MUTED = "#416074"
PAPER = "#FDFDFB"
LINE = "#C8D8DD"


@lru_cache(None)
def font(size):
    return ImageFont.load_default(size=size)


class Page:
    def __init__(self, title, description, width=1520, height=856):
        self.image = Image.new("RGB", (width, height), PAPER)
        self.pen = ImageDraw.Draw(self.image)
        self.width = width
        self.height = height
        self.text(44, 50, title, 37, bold=True)
        self.text(44, 99, description, 23, MUTED)
        self.line(44, 137, self.width - 44, 137)

    def text(self, x, y, label, size=20, c=INK, anchor="lm", bold=False):
        fmt = dict(anchor=anchor, font=font(size), stroke_width=int(bold))
        box = self.pen.textbbox((x, y), str(label), **fmt)
        assert min(box) >= 0 and box[2] <= self.width and box[3] <= self.height, (
            label,
            box,
        )
        self.pen.text((x, y), str(label), fill=c, **fmt)

    def line(self, x, y, u, v, c=LINE, w=2):
        self.pen.line((x, y, u, v), fill=c, width=w)

    def mark(self, x, y, r, c, shape="o"):
        tool = self.pen
        if shape == "o":
            tool.ellipse((x - r, y - r, x + r, y + r), fill=c)
        elif shape == "square":
            tool.rectangle((x - r, y - r, x + r, y + r), fill=c)
        elif shape == "ring":
            tool.ellipse((x - r, y - r, x + r, y + r), outline=c, width=3)
        else:
            tool.polygon([(x, y - r), (x + r, y), (x, y + r), (x - r, y)], fill=c)

    def footer(self, message, qualifier):
        y = self.height - 117
        self.line(44, y, self.width - 44, y)
        self.text(44, y + 38, message, 22, bold=True)
        self.text(44, y + 81, qualifier, 21, MUTED)

    def png(self):
        buffer = io.BytesIO()
        self.image.save(buffer, format="PNG", optimize=True)
        return buffer.getvalue()
