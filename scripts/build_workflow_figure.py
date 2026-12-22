from pathlib import Path
from html import escape
import argparse
import math
import os

from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor


def register_fonts():
    windows = Path(os.environ.get("WINDIR", "C:/Windows")) / "Fonts"
    candidates = [
        (windows / "arial.ttf", windows / "arialbd.ttf"),
        (
            Path("/Library/Fonts/Supplemental/Arial.ttf"),
            Path("/Library/Fonts/Supplemental/Arial Bold.ttf"),
        ),
    ]
    if not any(a.is_file() and b.is_file() for a, b in candidates):
        from matplotlib import font_manager

        for family in ("Arial", "Liberation Sans", "DejaVu Sans"):
            try:
                pair = tuple(
                    Path(
                        font_manager.findfont(
                            font_manager.FontProperties(family=[family], weight=weight),
                            fallback_to_default=False,
                        )
                    )
                    for weight in ("normal", "bold")
                )
                candidates.append(pair)
                break
            except ValueError:
                continue
    for regular, bold in candidates:
        if regular.is_file() and bold.is_file():
            fm.registerFont(TTFont("R", str(regular)))
            fm.registerFont(TTFont("B", str(bold)))
            return
    raise RuntimeError("Install Arial or Liberation Sans to render Figure 1.")


def draw(output, png=False):
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    stem = output
    pdf = H = W = svg = None
    register_fonts()
    ink = "#192730"
    grey = "#495861"
    rule = "#a6b4ba"
    white = "#ffffff"

    def start(w, h):
        nonlocal pdf, H, W, svg

        W, H = w, h
        pdf = canvas.Canvas(
            str(stem.with_suffix(".pdf")),
            pagesize=(540, 540 * h / w),
            initialFontName="R",
        )
        pdf.setTitle("Figure 1")
        pdf.scale(540 / w, 540 / w)
        svg = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="540pt" height="{540 * h / w}pt" viewBox="0 0 {w} {h}">'
        ]
        rect(0, 0, w, h, white)

    def rect(x, y, w, h, fill, edge=None, lw=1.3):
        pdf.setFillColor(HexColor(fill))
        pdf.setStrokeColor(HexColor(edge or fill))
        pdf.setLineWidth(lw)
        pdf.rect(x, H - y - h, w, h, stroke=int(bool(edge)), fill=1)
        svg.append(
            f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{fill}" stroke="{edge or "none"}" stroke-width="{lw}"/>'
        )

    def line(x, y, u, v, color=rule, lw=1.5):
        pdf.setStrokeColor(HexColor(color))
        pdf.setLineWidth(lw)
        pdf.line(x, H - y, u, H - v)
        svg.append(
            f'<line x1="{x}" y1="{y}" x2="{u}" y2="{v}" stroke="{color}" stroke-width="{lw}"/>'
        )

    def arrow(x, y, u, v, col=grey):
        a = math.atan2(v - y, u - x)
        line(x, y, u, v, col, 2)
        for angle in (a - 0.48, a + 0.48):
            line(u, v, u - 9 * math.cos(angle), v - 9 * math.sin(angle), col, 2)

    def text(x, y, s, size=19, b=False, col=ink, align="start", limit=None):
        f = "B" if b else "R"
        width = fm.stringWidth(s, f, size)
        if limit and width > limit:
            size = round(size * limit / width, 2)

            width = fm.stringWidth(s, f, size)
        left = x - width * {"start": 0, "middle": 0.5, "end": 1}[align]
        assert left >= -1 and left + width <= W + 1 and y < H, (s, left, width)
        pdf.setFont(f, size)
        pdf.setFillColor(HexColor(col))
        pdf.drawString(left, H - y, s)
        svg.append(
            f'<text x="{x}" y="{y}" fill="{col}" font-family="Arial, sans-serif" font-size="{size}" font-weight="{700 if b else 400}" text-anchor="{align}">{escape(s)}</text>'
        )

    def mid(x, y, s, size=19, b=False, col=ink, limit=None):
        text(x, y, s, size, b, col, "middle", limit)

    def split(x, y, left, right, base):
        line(x, y, x, y + 12, grey, 2)
        line(left, y + 12, right, y + 12, grey, 2)
        for u in (left, right):
            arrow(u, y + 12, u, base)

    start(1000, 1020)
    ink = "#192D3D"
    grey = "#454545"

    def node(x, y, w, k, title, lines):
        h = 54 + len(lines) * 27
        fills = dict(
            a="#E1EFFB", b="#DBF3EE", c="#E8F3DD", d="#FDEAD9", e="#EEE7F9", f="#FCF1CC"
        )
        rect(x, y, w, h, fills[k], ink, 1.6)
        text(x + 15, y + 30, k, 24, True)
        text(x + 47, y + 30, title, 21, True, ink, limit=w - 56)
        line(x + 15, y + 42, x + w - 15, y + 42, ink, 1)
        for i, s in enumerate(lines):
            bold = k in "ef" and i % 2 == 0 or k == "d" and i in (0, 2)
            text(x + 16, y + 68 + i * 27, s, 18, bold, ink, limit=w - 32)
        return y + h

    node(
        130,
        16,
        740,
        "a",
        "Penn perifusion profiles linked to donor HbA1c",
        [
            "Human Pancreas Analysis Program • PANC-DB",
            "112 donors  |  69 without diabetes and 43 with type 2 diabetes",
            "Separate 130-donor samples for covariance fitting and expanded AA analysis",
        ],
    )
    arrow(500, 151, 500, 183, ink)
    node(
        130,
        185,
        740,
        "b",
        "Calculate the glucagon increment for each donor",
        [
            "Basal fractions 1–12  →  mixed amino acid (AA) fractions 14–43",
            "AA increment = mean log(glucagon + 2) during AA − corresponding basal mean",
            "Comparator = mean log(glucagon + 2) during KCl − corresponding wash mean",
        ],
    )
    split(500, 320, 250, 750, 362)
    node(
        19,
        364,
        462,
        "c",
        "Estimate the association with HbA1c",
        [
            "Linear regression with HC3 confidence intervals",
            "Slope per 10 mmol/mol higher HbA1c",
            "Adjust for age, sex, BMI and isolation year",
            "Repeat in the 43 donors with type 2 diabetes",
        ],
    )
    node(
        519,
        364,
        462,
        "d",
        "Compare responses within donors",
        [
            "Stimulus contrast",
            "AA − basal versus KCl − wash",
            "Timing contrast",
            "Early AA (14–18) versus late AA (31–43)",
        ],
    )
    for x in [250, 750]:
        arrow(x, 526, x, 555, ink)
    for x, first, second in [
        (250, "Check the original secretion scale", "Analyse GLS estimates separately"),
        (
            750,
            "Vary timing and measurement assumptions",
            "Account for later secretion and glucagon stores",
        ),
    ]:
        mid(x, 586, first, 19, True, ink, 450)
        mid(x, 613, second, 18, False, ink, 451)
    line(20, 643, 980, 643, ink, 2)
    mid(500, 679, "Complementary analyses", 23, True, ink)
    node(
        19,
        705,
        462,
        "e",
        "Compare related functional data",
        [
            "Vanderbilt perifusion • 81 donors",
            "66 donors also contributed to Penn",
            "IIDP perifusion • 299 donors",
            "Glucose responses under a different protocol",
            "HumanIslets • 77 donors",
            "Alpha-cell exocytosis at 5 mmol/l glucose",
        ],
    )
    node(
        519,
        705,
        462,
        "f",
        "Evaluate other sources of variation",
        [
            "Measurement and simulation",
            "Assay limits and estimator calibration",
            "Matched islet assays",
            "Insulin, respiration, calcium and expression",
            "Exploratory molecular analyses",
            "RNA programmes, splicing and enhancer DNA",
        ],
    )
    text(
        20,
        957,
        "KCl fractions 125–140 were compared with wash fractions 105–123. BMI, body mass index.",
        17,
        False,
        grey,
    )
    text(
        20,
        985,
        "GLS, generalised least squares. Fraction numbers refer to the Penn protocol.",
        17,
        False,
        grey,
    )

    svg.append("</svg>")
    output.write_text("\n".join(svg), encoding="utf8", newline="\r\n")
    pdf.save()
    if png:
        import pypdfium2 as pdfium

        document = pdfium.PdfDocument(str(output.with_suffix(".pdf")))
        try:
            page = document[0]
            bitmap = page.render(scale=4)
            bitmap.to_pil().save(output.with_suffix(".png"))
            bitmap.close()
            page.close()
        finally:
            document.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Render the six-panel human-islet study workflow as SVG and vector PDF."
    )
    parser.add_argument("output", type=Path, help="Destination SVG path")
    parser.add_argument("--png", action="store_true", help="Also render a PNG for Word")
    args = parser.parse_args()
    if args.output.suffix.lower() != ".svg":
        parser.error("Specify an SVG filename.")
    draw(args.output, png=args.png)
