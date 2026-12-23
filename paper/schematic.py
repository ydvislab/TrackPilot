"""Schematic figures drawn twice from one list of shapes: with matplotlib (the PDF in the paper) and as native
PowerPoint shapes (an editable .pptx with the same geometry, colours and text).

Coordinates are inches from the lower left corner of the figure. A shape is a dict with a `kind`:
  rect   x, y, w, h, fill, edge, lw (pt), radius (in, 0 = square corners)
  line   xs, ys, color, lw                     (open polyline)
  arrow  p, q, color, lw, rad                   (rad = 0: straight; otherwise a curve as matplotlib's arc3)
  text   x, y, runs, size, ha, color, bold, rot (y is the baseline; for rot = 90, (x, y) is the centre)
  badge  x, y, n                                (white number in a black circle, centred at (x, y))
Every shape may carry `z` (drawing order) and `group` (shapes with the same group become one PowerPoint group).
Text is a list of runs (text, math): math runs are set in Computer Modern italic, as in LaTeX.

PowerPoint shows the same type only with the fonts in paper/fonts installed (LM Sans 8, LM Sans 10 bold,
LM Roman 8 italic); otherwise it substitutes another font and the text widths change slightly.
"""
from matplotlib.font_manager import FontProperties
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle
from matplotlib.textpath import TextToPath

import figstyle as st

TEX = {"ŷ": r"\hat{y}", "ρ": r"\rho"}      # math runs whose TeX differs from the text
PPT_FONT, PPT_BOLD, PPT_MATH = "LM Sans 8", "LM Sans 10", "LM Roman 8"
BADGE_R = 5.6                              # badge radius, points


def rect(x, y, w, h, fill=None, edge=None, lw=0.0, radius=0.0, **kw):
    return dict(kind="rect", x=x, y=y, w=w, h=h, fill=fill, edge=edge, lw=lw, radius=radius, **kw)


def line(xs, ys, color=st.INK, lw=0.6, **kw):
    return dict(kind="line", xs=list(xs), ys=list(ys), color=color, lw=lw, **kw)


def arrow(p, q, color=st.INK, lw=0.9, rad=0.0, dash=False, **kw):
    return dict(kind="arrow", p=p, q=q, color=color, lw=lw, rad=rad, dash=dash, **kw)


def text(x, y, runs, size=8, ha="left", color=st.INK, bold=False, rot=0, **kw):
    runs = [(runs, False)] if isinstance(runs, str) else runs
    return dict(kind="text", x=x, y=y, runs=runs, size=size, ha=ha, color=color, bold=bold, rot=rot, **kw)


def badge(x, y, n, **kw):
    return dict(kind="badge", x=x, y=y, n=n, **kw)


def mathtext(runs):
    return "".join(f"${TEX.get(t, t)}$" if m else t for t, m in runs)


def text_width(runs, size=8, bold=False):
    """Width in inches of a text as matplotlib sets it (fonts from figstyle.setup())."""
    s = mathtext(runs)
    prop = FontProperties(family=st.FONT, size=size, weight="bold" if bold else "normal")
    w, _, _ = TextToPath().get_text_width_height_descent(s, prop, ismath="$" in s)
    return w / 72


# ---- matplotlib -------------------------------------------------------------------------------------------------
def draw_mpl(ax, shapes):
    """Draw on an axes whose data coordinates are figure inches."""
    for s in sorted(shapes, key=lambda s: s.get("z", 0)):
        z, k = s.get("z", 0), s["kind"]
        if k == "rect":
            kw = dict(fc=s["fill"] or "none", ec=s["edge"] or "none", lw=s["lw"], zorder=z)
            if s["radius"]:
                ax.add_patch(FancyBboxPatch((s["x"], s["y"]), s["w"], s["h"], mutation_aspect=1,
                                            boxstyle=f"round,pad=0,rounding_size={s['radius']}", **kw))
            else:
                ax.add_patch(Rectangle((s["x"], s["y"]), s["w"], s["h"], **kw))
        elif k == "line":
            ax.plot(s["xs"], s["ys"], color=s["color"], lw=s["lw"], zorder=z, solid_capstyle="butt")
        elif k == "arrow":
            ax.add_patch(FancyArrowPatch(s["p"], s["q"], arrowstyle="-|>", mutation_scale=8, lw=s["lw"],
                                         color=s["color"], shrinkA=0, shrinkB=0, zorder=z,
                                         linestyle=(0, (2.4, 1.6)) if s.get("dash") else "-",
                                         connectionstyle=f"arc3,rad={s['rad']}"))
        elif k == "text":
            ax.text(s["x"], s["y"], mathtext(s["runs"]), ha=s["ha"], va="center" if s["rot"] else "baseline",
                    rotation=s["rot"], fontsize=s["size"], color=s["color"],
                    fontweight="bold" if s["bold"] else "normal", zorder=z)
        elif k == "badge":
            st.badge(ax, s["x"], s["y"], s["n"], r=BADGE_R)


# ---- PowerPoint -------------------------------------------------------------------------------------------------
def to_pptx(shapes, path, size, pictures=()):
    """Write the shapes as native PowerPoint shapes on one slide of `size` (inches); `pictures` are (file, x, y, w)
    placed under them (for data panels)."""
    from pptx import Presentation
    from pptx.dml.color import RGBColor
    from pptx.enum.shapes import MSO_CONNECTOR, MSO_SHAPE
    from pptx.enum.text import MSO_ANCHOR, MSO_AUTO_SIZE, PP_ALIGN
    from pptx.oxml.ns import qn
    from pptx.util import Emu, Inches, Pt
    from lxml import etree

    W, H = size
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(W), Inches(H)
    slide = prs.slides.add_slide(prs.slide_layouts[6])

    def rgb(c):
        return RGBColor.from_string(c.lstrip("#").upper())

    def X(x):
        return Inches(x)

    def Y(y):                      # figure inches (y up) -> slide EMU (y down)
        return Inches(H - y)

    def style_line(shape, color, lw, head=False, dash=False):
        ln = shape.line
        if color is None or lw <= 0:
            ln.fill.background()
            return
        ln.color.rgb = rgb(color)
        ln.width = Pt(lw)
        if dash:
            from pptx.enum.dml import MSO_LINE_DASH_STYLE
            ln.dash_style = MSO_LINE_DASH_STYLE.DASH
        if head:
            el = ln._get_or_add_ln()
            for tag in ("a:headEnd", "a:tailEnd"):
                for old in el.findall(qn(tag)):
                    el.remove(old)
            etree.SubElement(el, qn("a:tailEnd"), type="triangle", w="med", len="med")

    for f, x, y, w in pictures:
        slide.shapes.add_picture(f, X(x), Y(y), width=Inches(w))

    groups = {}

    def target(s):
        g = s.get("group")
        if g is None:
            return slide.shapes
        if g not in groups:
            groups[g] = slide.shapes.add_group_shape()
            groups[g].name = g
        return groups[g].shapes

    def add_text(tree, s, w_box=None):
        size = s["size"]
        w_box = w_box or text_width(s["runs"], size, s["bold"]) + 0.06
        h_box = 1.25 * size / 72
        if s["rot"]:
            cx, cy = s["x"], s["y"]
        else:
            cx = {"left": s["x"] + w_box / 2 - 0.03, "center": s["x"], "right": s["x"] - w_box / 2 + 0.03}[s["ha"]]
            cy = s["y"] + 0.33 * size / 72      # the box's middle sits a third of an em above the baseline
        tb = tree.add_textbox(X(cx - w_box / 2), Y(cy + h_box / 2), Inches(w_box), Inches(h_box))
        tf = tb.text_frame
        tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
        tf.word_wrap = False
        tf.auto_size = MSO_AUTO_SIZE.NONE
        tf.vertical_anchor = MSO_ANCHOR.MIDDLE
        p = tf.paragraphs[0]
        p.alignment = {"left": PP_ALIGN.LEFT, "center": PP_ALIGN.CENTER, "right": PP_ALIGN.RIGHT}[
            "center" if s["rot"] else s["ha"]]
        for t, m in s["runs"]:
            r = p.add_run()
            r.text = t
            r.font.size = Pt(size)
            r.font.color.rgb = rgb(s["color"])
            r.font.name = PPT_MATH if m else (PPT_BOLD if s["bold"] else PPT_FONT)
            r.font.bold = bool(s["bold"]) and not m
            r.font.italic = bool(m)
        if s["rot"]:
            tb.rotation = -s["rot"] % 360
        return tb

    for s in sorted(shapes, key=lambda s: s.get("z", 0)):
        tree, k = target(s), s["kind"]
        if k == "rect":
            kind = MSO_SHAPE.ROUNDED_RECTANGLE if s["radius"] else MSO_SHAPE.RECTANGLE
            sh = tree.add_shape(kind, X(s["x"]), Y(s["y"] + s["h"]), Inches(s["w"]), Inches(s["h"]))
            if s["radius"]:
                sh.adjustments[0] = min(0.5, s["radius"] / min(s["w"], s["h"]))
            if s["fill"]:
                sh.fill.solid()
                sh.fill.fore_color.rgb = rgb(s["fill"])
            else:
                sh.fill.background()
            style_line(sh, s["edge"], s["lw"])
            sh.shadow.inherit = False
        elif k == "line":
            pts = [(X(x), Y(y)) for x, y in zip(s["xs"], s["ys"])]
            if len(pts) == 2:
                sh = tree.add_connector(MSO_CONNECTOR.STRAIGHT, *pts[0], *pts[1])
            else:
                fb = tree.build_freeform(*pts[0], scale=1.0)
                fb.add_line_segments(pts[1:], close=False)
                sh = fb.convert_to_shape()
                sh.fill.background()
            style_line(sh, s["color"], s["lw"])
            sh.shadow.inherit = False
        elif k == "arrow":
            (x1, y1), (x2, y2) = s["p"], s["q"]
            if not s["rad"]:
                sh = tree.add_connector(MSO_CONNECTOR.STRAIGHT, X(x1), Y(y1), X(x2), Y(y2))
            else:   # quadratic Bezier through matplotlib's arc3 control point, as an editable curve
                cx, cy = (x1 + x2) / 2 + s["rad"] * (y2 - y1), (y1 + y2) / 2 - s["rad"] * (x2 - x1)
                fb = tree.build_freeform(X(x1), Y(y1), scale=1.0)
                fb.add_line_segments([(X(cx), Y(cy)), (X(x2), Y(y2))], close=False)
                sh = fb.convert_to_shape()
                geom = sh._element.spPr.find(qn("a:custGeom")).find(qn("a:pathLst")).find(qn("a:path"))
                lns = geom.findall(qn("a:lnTo"))
                q = etree.SubElement(geom, qn("a:quadBezTo"))
                for ln_ in lns:
                    q.append(ln_.find(qn("a:pt")))
                    geom.remove(ln_)
                sh.fill.background()
            style_line(sh, s["color"], s["lw"], head=True, dash=s.get("dash", False))
            sh.shadow.inherit = False
        elif k == "text":
            add_text(tree, s)
        elif k == "badge":
            r = BADGE_R / 72
            sh = tree.add_shape(MSO_SHAPE.OVAL, X(s["x"] - r), Y(s["y"] + r), Inches(2 * r), Inches(2 * r))
            sh.fill.solid()
            sh.fill.fore_color.rgb = rgb(st.INK)
            sh.line.fill.background()
            sh.shadow.inherit = False
            tf = sh.text_frame
            tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
            tf.vertical_anchor = MSO_ANCHOR.MIDDLE
            tf.word_wrap = False
            p = tf.paragraphs[0]
            p.alignment = PP_ALIGN.CENTER
            run = p.add_run()
            run.text = str(s["n"])
            run.font.size, run.font.bold, run.font.name = Pt(8), True, PPT_BOLD
            run.font.color.rgb = rgb(st.SURFACE)
    prs.save(path)
    print(f"wrote {path}")
