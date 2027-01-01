#!/usr/bin/env python3
"""Build the Agile Sans variable font from the single-weight AgileSans.otf.

    pip install -r scripts/requirements.txt
    python scripts/build_variable.py

Axes
  wght  300-700, default 400. Default = the original drawing. The Light and Bold
        extremes are synthesized: every outline point moves along its normal by
        an amount that depends on how thick the stroke is at that point, so thin
        strokes survive in Light and counters stay open in Bold.
  SPAC  -50-100, default 0. Font units (1/1000 em) added to each advance width.

All masters are derived from the same split outline, so they always have the
same points in the same order. Edit AgileSans.sfd, re-export AgileSans.otf,
then run this again to refresh the variable font.
"""
import math
from pathlib import Path

import numpy as np
from fontTools.cu2qu import curves_to_quadratic
from fontTools.designspaceLib import (
    AxisDescriptor, DesignSpaceDocument, InstanceDescriptor, SourceDescriptor)
from fontTools.fontBuilder import FontBuilder
from fontTools.otlLib.builder import buildStatTable
from fontTools.pens.recordingPen import RecordingPen
from fontTools.pens.ttGlyphPen import TTGlyphPen
from fontTools.ttLib import TTFont, newTable
from fontTools import varLib
from shapely.geometry import LineString, Point, Polygon
from shapely.ops import unary_union

ROOT = Path(__file__).resolve().parent.parent
SOURCE = ROOT / "AgileSans.otf"
OUT = ROOT / "variable"
FILE = "AgileSans[SPAC,wght]"

LIGHT, REGULAR, BOLD = 300, 400, 700
SPAC_MIN, SPAC_MAX = -50, 100
LIGHT_BASE, LIGHT_FACTOR = 5, 0.24  # inward offset = factor * thickness - base
LIGHT_LIMIT = 0.2          # Light may remove at most this share of a stroke, per side
BOLD_BASE, BOLD_FACTOR = 9, 0.14   # outward offset = base + factor * thickness
COUNTER_LIMIT = 0.24       # Bold may use at most this share of a gap, per side
MAX_SEG = 45               # split curves into pieces about this long
SMOOTH = 22                # smoothing distance along the outline, in units
KEEP_HEIGHT_OVER = 300     # glyphs taller than this keep their original height
MAX_ERR = 0.6              # cubic to quadratic tolerance, in units


# ---------- outline helpers ----------

def read_contours(glyphset, name):
    """Closed contours as lists of cubic segments, each a (4, 2) array."""
    pen = RecordingPen()
    glyphset[name].draw(pen)
    contours, segs, cur, start = [], [], None, None
    for op, args in pen.value:
        if op == "moveTo":
            segs, cur = [], np.array(args[0], float)
            start = cur
        elif op in ("lineTo", "curveTo"):
            pts = [np.array(a, float) for a in args]
            if op == "lineTo":
                pts = [cur + (pts[0] - cur) / 3, cur + (pts[0] - cur) * 2 / 3, pts[0]]
            if any(np.hypot(*(p - cur)) > 0 for p in pts):
                segs.append(np.array([cur, *pts]))
            cur = pts[-1]
        elif op == "closePath":
            if np.hypot(*(cur - start)) > 0:
                d = start - cur
                segs.append(np.array([cur, cur + d / 3, cur + d * 2 / 3, start]))
            contours.append(segs)
        else:
            raise ValueError(f"{name}: unexpected {op}")
    return contours


def bez(s, t):
    t = np.asarray(t, float)[:, None]
    return ((1 - t) ** 3 * s[0] + 3 * (1 - t) ** 2 * t * s[1]
            + 3 * (1 - t) * t ** 2 * s[2] + t ** 3 * s[3])


def split(s, n):
    """Split a cubic into n pieces; the drawn curve does not change."""
    out = []
    for i in range(n, 1, -1):
        t = 1 / i
        a, b, c = (s[k] + (s[k + 1] - s[k]) * t for k in range(3))
        d, e = a + (b - a) * t, b + (c - b) * t
        m = d + (e - d) * t
        out.append(np.array([s[0], a, d, m]))
        s = np.array([m, e, c, s[3]])
    return out + [s]


def length(s):
    p = bez(s, np.linspace(0, 1, 9))
    return np.hypot(*np.diff(p, axis=0).T).sum()


def flatten(contour, n=8):
    return np.vstack([bez(s, np.linspace(0, 1, n, endpoint=False)) for s in contour])


def unit(v):
    n = math.hypot(*v)
    return v / n if n > 1e-9 else np.zeros(2)


def shape_of(contours):
    """Filled region under the nonzero rule (outer and inner wind oppositely)."""
    polys = [Polygon(flatten(c)) for c in contours]
    outer_sign = np.sign(max((signed_area(flatten(c)) for c in contours), key=abs))
    solid = unary_union([p.buffer(0) for p, c in zip(polys, contours)
                         if np.sign(signed_area(flatten(c))) == outer_sign])
    holes = [p.buffer(0) for p, c in zip(polys, contours)
             if np.sign(signed_area(flatten(c))) != outer_sign]
    return solid.difference(unary_union(holes)) if holes else solid


def signed_area(p):
    q = np.roll(p, -1, axis=0)
    return 0.5 * np.sum(p[:, 0] * q[:, 1] - q[:, 0] * p[:, 1])


# ---------- stroke thickness ----------

class Thickness:
    def __init__(self, contours):
        self.shape = shape_of(contours)
        self.edge = self.shape.boundary
        # Largest inscribed discs, sampled on a grid.
        x0, y0, x1, y1 = self.shape.bounds
        step = 5
        xs, ys = np.meshgrid(np.arange(x0, x1, step), np.arange(y0, y1, step))
        discs = [(x, y, self.edge.distance(p)) for x, y in zip(xs.flat, ys.flat)
                 if self.shape.contains(p := Point(x, y))]
        self.discs = np.array(discs)

    def ray(self, p, n, far=400):
        """Distance from p to the next outline crossing in direction n."""
        hit = self.edge.intersection(LineString([p + n * 1.5, p + n * far]))
        return far if hit.is_empty else hit.distance(Point(p))

    def narrowest(self, p, n, spread=0.5):
        """Like ray(), but the shortest over a fan of directions around n."""
        a = math.atan2(n[1], n[0])
        return min(self.ray(p, np.array([math.cos(a + d), math.sin(a + d)]))
                   for d in np.linspace(-spread, spread, 7))

    def stroke(self, p, inward):
        """Stroke width at p: the biggest disc touching p, capped by the ray."""
        d = np.hypot(self.discs[:, 0] - p[0], self.discs[:, 1] - p[1])
        r = self.discs[:, 2]
        near = r[d <= r * 1.35 + 4]
        disc = 2 * near.max() if len(near) else 20
        return min(disc, 1.15 * self.ray(p, inward))


# ---------- weight synthesis ----------

def reweight(contours, mode):
    """Return contours with the same structure, lighter or bolder."""
    if not contours:
        return contours
    th = Thickness(contours)
    sign = np.sign(max((signed_area(flatten(c)) for c in contours), key=abs))
    result = []
    for segs in contours:
        n = len(segs)
        nodes = np.array([s[0] for s in segs])
        tin, tout = [], []
        for i in range(n):
            a, b = segs[i - 1], segs[i]
            tin.append(next(u for k in (2, 1, 0) if (u := unit(a[3] - a[k])).any()))
            tout.append(next(u for k in (1, 2, 3) if (u := unit(b[k] - b[0])).any()))
        # Outward is to the right of travel for a counter-clockwise outline.
        out = lambda t: sign * np.array([t[1], -t[0]])
        amount, direction = np.zeros(n), np.zeros((n, 2))
        cap = np.full(n, np.inf)
        for i in range(n):
            bis = unit(out(tin[i]) + out(tout[i]))
            if not bis.any():
                bis = tin[i]
            t = th.stroke(nodes[i], -bis)
            if mode == "light":
                amount[i] = -max(LIGHT_FACTOR * t - LIGHT_BASE, 2)
            else:
                amount[i] = min(BOLD_BASE + BOLD_FACTOR * t,
                                COUNTER_LIMIT * th.ray(nodes[i], bis))
            # Never use up a narrow stroke (Light) or a narrow gap (Bold). The
            # rays mean nothing at a tip pointing the way we look from, so skip it.
            facing = -bis if mode == "light" else bis
            turn_in = (tin[i][0] * tout[i][1] - tin[i][1] * tout[i][0]) * sign
            closing = turn_in > 0 if mode == "light" else turn_in < 0
            corner = tin[i] @ tout[i] < 0.7
            if not (corner and closing):
                limit = LIGHT_LIMIT if mode == "light" else COUNTER_LIMIT
                cap[i] = limit * th.narrowest(nodes[i], facing, 1.1 if corner else 0.5)
            # Miter at corners, limited so that sharp tips do not shoot out.
            direction[i] = bis / max(bis @ out(tout[i]), 0.75)
        # Smooth the offset along the outline.
        lens = np.array([length(s) for s in segs])
        pos = np.concatenate([[0], np.cumsum(lens)[:-1]])
        total = lens.sum()
        gap = np.abs(pos[:, None] - pos[None])
        gap = np.minimum(gap, total - gap)
        def smooth(v, dist):
            w = np.exp(-0.5 * (gap / dist) ** 2) * (lens + np.roll(lens, 1))[None]
            return w @ v / w.sum(1)
        amount = smooth(amount, SMOOTH)
        amount = smooth(np.clip(amount, -cap, cap), SMOOTH / 2)
        amount = np.clip(amount, -cap, cap)
        move = direction * amount[:, None]
        # Where a small detail would turn inside out, move it as one piece.
        chord = np.roll(nodes, -1, 0) - nodes
        for _ in range(300):
            new = nodes + move
            nc = np.roll(new, -1, 0) - new
            bad = np.where((nc * chord).sum(1) < 0.3 * (chord ** 2).sum(1))[0]
            if not len(bad):
                break
            for i in bad:
                j = (i + 1) % n
                mean = (move[i] + move[j]) / 2
                move[i] += 0.5 * (mean - move[i])
                move[j] += 0.5 * (mean - move[j])
        new = nodes + move
        nc = np.roll(new, -1, 0) - new
        # Handles: scale with the chord, turn with the outline around them.
        ang = np.arctan2(chord[:, 0] * nc[:, 1] - chord[:, 1] * nc[:, 0],
                         (chord * nc).sum(1))
        scale = np.hypot(*nc.T) / np.maximum(np.hypot(*chord.T), 1e-6)
        rot_in, rot_out = np.zeros(n), np.zeros(n)
        for i in range(n):
            if tin[i] @ tout[i] > 0.97:
                wa, wb = lens[i - 1], lens[i]
                rot_in[i] = rot_out[i] = (ang[i - 1] * wa + ang[i] * wb) / (wa + wb)
            else:
                rot_in[i], rot_out[i] = ang[i - 1], ang[i]
        def turn(v, a):
            c, s = math.cos(a), math.sin(a)
            return np.array([c * v[0] - s * v[1], s * v[0] + c * v[1]])
        segs2 = []
        for i, s in enumerate(segs):
            j = (i + 1) % n
            segs2.append(np.array([
                new[i], new[i] + turn(s[1] - s[0], rot_out[i]) * scale[i],
                new[j] + turn(s[2] - s[3], rot_in[j]) * scale[i], new[j]]))
        result.append(segs2)
    return result


def bounds(contours):
    p = np.vstack([flatten(c) for c in contours])
    return (*p.min(0), *p.max(0))


def fit_metrics(contours, ref, width):
    """Keep original height and side bearings; return contours and advance."""
    x0, y0, x1, y1 = bounds(ref)
    a0, b0, a1, b1 = bounds(contours)
    sy, ty = 1, 0
    if y1 - y0 > KEEP_HEIGHT_OVER:
        sy = (y1 - y0) / (b1 - b0)
        ty = y0 - b0 * sy
    moved = [[s * [1, sy] + [x0 - a0, ty] for s in c] for c in contours]
    return moved, width + (a1 - a0) - (x1 - x0)


# ---------- fonts ----------

def to_glyphs(masters):
    """Convert matching cubic contours to matching TrueType glyphs."""
    pens = [TTGlyphPen(None) for _ in masters]
    for group in zip(*masters):
        for pen, c in zip(pens, group):
            pen.moveTo(tuple(c[0][0]))
        for i, segs in enumerate(zip(*group)):
            quads = curves_to_quadratic([[tuple(p) for p in s] for s in segs],
                                        [MAX_ERR] * len(segs))
            last = i == len(group[0]) - 1
            for pen, q, c in zip(pens, quads, group):
                pts = list(q[1:])
                if last:
                    pts[-1] = tuple(c[0][0])
                pen.qCurveTo(*pts)
        for pen in pens:
            pen.closePath()
    # Rounding can make a point removable in one master only, so keep them all.
    return [pen.glyph(dropImpliedOnCurves=False) for pen in pens]


def make_master(src, glyphs, widths):
    order = src.getGlyphOrder()
    fb = FontBuilder(src["head"].unitsPerEm, isTTF=True)
    fb.setupGlyphOrder(order)
    fb.setupCharacterMap(src.getBestCmap())
    fb.setupGlyf(glyphs)
    glyf = fb.font["glyf"]
    fb.setupHorizontalMetrics({
        g: (round(widths[g]), getattr(glyf[g], "xMin", 0) or 0) for g in order})
    h = src["hhea"]
    fb.setupHorizontalHeader(ascent=h.ascent, descent=h.descent, lineGap=h.lineGap)
    fb.font["OS/2"] = src["OS/2"]
    fb.font["name"] = newTable("name")
    fb.font["name"].names = []
    fb.setupPost(underlinePosition=src["post"].underlinePosition,
                 underlineThickness=src["post"].underlineThickness)
    return fb.font


def main():
    src = TTFont(SOURCE)
    gs = src.getGlyphSet()
    order = src.getGlyphOrder()
    keys = ["regular", "light", "bold", "tight", "loose"]
    glyphs = {k: {} for k in keys}
    widths = {k: {} for k in keys}
    for g in order:
        width = gs[g].width
        reg = [[p for s in c for p in split(s, max(1, round(length(s) / MAX_SEG)))]
               for c in read_contours(gs, g)]
        m = {"regular": (reg, width)}
        for k in ("light", "bold"):
            m[k] = (fit_metrics(reweight(reg, k), reg, width)
                    if reg and g != ".notdef" else (reg, width))
        for k, v in (("tight", SPAC_MIN), ("loose", SPAC_MAX)):
            v = v if width and g != ".notdef" else 0
            m[k] = ([[s + [v / 2, 0] for s in c] for c in reg], width + v)
        for k, glyph in zip(keys, to_glyphs([m[k][0] for k in keys])):
            glyphs[k][g] = glyph
            widths[k][g] = m[k][1]

    ds = DesignSpaceDocument()
    for tag, name, lo, de, hi in (("wght", "Weight", LIGHT, REGULAR, BOLD),
                                  ("SPAC", "Spacing", SPAC_MIN, 0, SPAC_MAX)):
        ds.addAxis(AxisDescriptor(tag=tag, name=name, minimum=lo, default=de, maximum=hi))
    where = {"regular": (400, 0), "light": (LIGHT, 0), "bold": (BOLD, 0),
             "tight": (400, SPAC_MIN), "loose": (400, SPAC_MAX)}
    for k in keys:
        ds.addSource(SourceDescriptor(
            name=k, font=make_master(src, glyphs[k], widths[k]),
            location=dict(zip(("Weight", "Spacing"), where[k]))))
    styles = [("Light", 300), ("Regular", 400), ("Medium", 500),
              ("SemiBold", 600), ("Bold", 700)]
    for style, w in styles:
        ds.addInstance(InstanceDescriptor(
            familyName="Agile Sans Variable", styleName=style,
            postScriptFontName=f"AgileSansVariable-{style}",
            location={"Weight": w, "Spacing": 0}))

    # The family has its own name so it can be installed beside AgileSans.otf.
    master = ds.sources[0].font
    fb = FontBuilder(font=master)
    fb.setupNameTable({
        "familyName": "Agile Sans Variable", "styleName": "Regular",
        "uniqueFontIdentifier": "1.0;AgileSansVariable-Regular",
        "fullName": "Agile Sans Variable Regular", "version": "Version 1.0",
        "psName": "AgileSansVariable-Regular"}, mac=False)
    master["OS/2"].fsSelection |= 1 << 6  # REGULAR
    vf, _, _ = varLib.build(ds)
    # Gaps between letters are constant across weights, so kerning is too.
    vf["GPOS"] = src["GPOS"]
    vf["GDEF"] = src["GDEF"]
    vf["head"].created = src["head"].created
    vf["head"].modified = src["head"].modified  # reproducible output
    vf.recalcTimestamp = False
    gasp = vf["gasp"] = newTable("gasp")
    gasp.version, gasp.gaspRange = 1, {0xFFFF: 0x000F}
    for name in vf.getGlyphOrder():      # bold strokes may overlap each other
        gl = vf["glyf"][name]
        if gl.numberOfContours > 0:
            gl.flags[0] |= 0x40
    buildStatTable(vf, [
        dict(tag="wght", name="Weight", ordering=0, values=[
            dict(value=w, name=s, **({"flags": 2, "linkedValue": 700} if w == 400 else {}))
            for s, w in styles]),
        dict(tag="SPAC", name="Spacing", ordering=1, values=[
            dict(value=0, name="Default", flags=2)])], macNames=False)

    OUT.mkdir(exist_ok=True)
    vf.save(OUT / f"{FILE}.ttf")
    vf = TTFont(OUT / f"{FILE}.ttf", recalcTimestamp=False)
    vf.flavor = "woff2"
    vf.save(OUT / f"{FILE}.woff2")
    print("wrote", OUT / f"{FILE}.ttf", "and .woff2")


if __name__ == "__main__":
    main()
