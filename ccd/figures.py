"""Publication-quality figures for the cloning report.

Every figure: direct text labels on every mark (the relief rule), recessive
axes, a fixed categorical palette, and export to 300 dpi PNG plus SVG.
"""

from __future__ import annotations

import math
import textwrap
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Arc, FancyArrow, Patch, Rectangle, Wedge

from .style import (BACKBONE, FEATURE_COLORS, MONO, RULE, SERIES, STATUS,
                    SURFACE,
                    T_LABEL, T_MONO, T_SMALL, T_SUBTITLE, TEXT_PRIMARY,
                    TEXT_SECONDARY, TEXT_TERTIARY, apply_base_style,
                    feature_class, header_height, legend_for, provenance,
                    save, title_block)

apply_base_style()


@dataclass
class Feat:
    name: str
    start: int           # 1-based inclusive
    end: int
    strand: int = 1
    cls: str = "other"

    @property
    def length(self) -> int:
        return self.end - self.start + 1


@dataclass
class Site:
    name: str
    position: int        # 1-based cut position
    unique: bool = True


# ==========================================================================
# label layout
# ==========================================================================

def dedupe_features(features: list["Feat"]) -> list["Feat"]:
    """GenBank records routinely carry gene + CDS + misc_feature over the same
    span, which paints the arc three times and prints the label three times.
    Keep one per span, preferring the most informative name."""
    kept: list[Feat] = []
    for f in sorted(features, key=lambda x: (x.start, -x.length)):
        hit = None
        for k in kept:
            overlap = min(f.end, k.end) - max(f.start, k.start) + 1
            if overlap > 0 and overlap >= 0.8 * min(f.length, k.length):
                hit = k
                break
        if hit is None:
            kept.append(f)
            continue
        # prefer a real class over "other", then the shorter, cleaner name
        if hit.cls == "other" and f.cls != "other":
            hit.cls = f.cls
        if (len(f.name) < len(hit.name) and f.name.strip()) or \
                hit.name in ("?", ""):
            hit.name = f.name
    return kept


def features_from_record(record, *, max_label: int = 22) -> list["Feat"]:
    """Clean Feat list from a Biopython SeqRecord: short canonical labels,
    deterministic colour classes, duplicates collapsed."""
    from .style import short_label
    out: list[Feat] = []
    for f in record.features:
        if f.type in ("source", "gene"):
            continue
        # For regulatory elements the /note describes the element itself,
        # while /gene only says which gene it belongs to -- which would print
        # two different features both as "lacI".
        if f.type in ("regulatory", "protein_bind", "misc_feature",
                      "rep_origin", "terminator"):
            order = ("label", "note", "product", "gene")
        else:
            order = ("label", "gene", "product", "note")
        raw = next((f.qualifiers[k][0] for k in order
                    if f.qualifiers.get(k)), "")
        if not raw:
            continue
        out.append(Feat(short_label(raw, max_label),
                        int(f.location.start) + 1, int(f.location.end),
                        1 if f.location.strand in (1, None) else -1,
                        feature_class(raw, f.type)))
    return dedupe_features(out)


def _distribute(ys: list[float], lo: float, hi: float, gap: float
                ) -> list[float]:
    """Spread labels vertically so none collide, preserving order."""
    if not ys:
        return []
    order = sorted(range(len(ys)), key=lambda i: -ys[i])
    placed = [0.0] * len(ys)
    cursor = hi
    for rank, i in enumerate(order):
        y = min(ys[i], cursor)
        placed[i] = y
        cursor = y - gap
    # if we ran past the bottom, push the whole stack up and re-space evenly
    if cursor < lo - gap:
        n = len(order)
        span = hi - lo
        step = min(gap, span / max(n - 1, 1))
        for rank, i in enumerate(order):
            placed[i] = hi - rank * step
    return placed


# ==========================================================================
# Figure: circular plasmid map
# ==========================================================================

def circular_plasmid_map(outdir: Path, stem: str, *, name: str, length: int,
                         features: list[Feat], sites: list[Site],
                         number: str, title: str, subtitle: str = "",
                         note: str = "") -> list[Path]:
    """SnapGene-style circular map: feature arcs, radial site ticks, and
    elbow leader lines to a collision-free label column on each side."""
    features = dedupe_features(features)
    fig_h = 7.6
    fig = plt.figure(figsize=(10.2, fig_h))
    top = (header_height(subtitle) + 0.08) / fig_h
    ax = fig.add_axes([0.0, 0.08, 1.0, 1.0 - 0.08 - top])
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_xlim(-2.08, 2.08)
    ax.set_ylim(-1.40, 1.40)

    R = 1.0                      # backbone radius
    W = 0.085                    # feature arc width

    def ang(pos: int) -> float:
        """Position 1 at 12 o'clock, increasing clockwise."""
        return 90.0 - 360.0 * ((pos - 1) % length) / length

    def xy(pos: int, r: float) -> tuple[float, float]:
        a = math.radians(ang(pos))
        return r * math.cos(a), r * math.sin(a)

    # --- backbone -------------------------------------------------------
    ax.add_patch(plt.Circle((0, 0), R, fill=False, lw=2.0, color=BACKBONE,
                            zorder=1))

    # --- scale ticks ----------------------------------------------------
    step = 10 ** max(0, len(str(length // 6)) - 1)
    step = max(step, 500) if length > 3000 else max(step, 250)
    for pos in range(step, length + 1, step):
        x0, y0 = xy(pos, R - 0.022)
        x1, y1 = xy(pos, R + 0.022)
        ax.plot([x0, x1], [y0, y1], color=BACKBONE, lw=0.9, zorder=1)
        lx, ly = xy(pos, R - 0.1)
        ax.text(lx, ly, f"{pos:,}", ha="center", va="center",
                fontsize=T_SMALL - 1.2, color=TEXT_TERTIARY, zorder=2,
                rotation=0)

    # --- feature arcs ---------------------------------------------------
    classes = set()
    for f in features:
        classes.add(f.cls)
        colour = FEATURE_COLORS[f.cls]
        a_end, a_start = ang(f.end), ang(f.start)
        # Wedge takes CCW theta1->theta2; our angles run clockwise.
        theta1, theta2 = a_end, a_start
        if theta2 < theta1:
            theta2 += 360
        ax.add_patch(Wedge((0, 0), R + W / 2, theta1, theta2, width=W,
                           facecolor=colour, edgecolor=SURFACE, lw=1.6,
                           zorder=3))
        # direction arrowhead
        if f.strand and f.length > length * 0.012:
            tip = f.end if f.strand > 0 else f.start
            back = f.start if f.strand > 0 else f.end
            ta = math.radians(ang(tip))
            step_sign = -1 if f.strand > 0 else 1
            ba = math.radians(ang(tip) + step_sign * -2.6)
            tipxy = ((R) * math.cos(ta), (R) * math.sin(ta))
            ax.plot(*zip(((R + W / 2) * math.cos(ba), (R + W / 2) * math.sin(ba)),
                         tipxy,
                         ((R - W / 2) * math.cos(ba), (R - W / 2) * math.sin(ba))),
                    color=colour, lw=0.0)
            ax.add_patch(plt.Polygon([
                ((R + W / 2 + 0.018) * math.cos(ba),
                 (R + W / 2 + 0.018) * math.sin(ba)),
                ((R - W / 2 - 0.018) * math.cos(ba),
                 (R - W / 2 - 0.018) * math.sin(ba)),
                tipxy], closed=True, facecolor=colour, edgecolor=SURFACE,
                lw=0.8, zorder=4))

    # --- restriction site ticks ------------------------------------------
    for s in sites:
        x0, y0 = xy(s.position, R + W / 2)
        x1, y1 = xy(s.position, R + W / 2 + 0.07)
        ax.plot([x0, x1], [y0, y1], color=TEXT_PRIMARY, lw=1.1, zorder=5)

    # --- labels, split left / right ---------------------------------------
    items = []
    for f in features:
        mid = f.start + (f.length // 2)
        items.append((mid, f.name, FEATURE_COLORS[f.cls], False, ""))
    for s in sites:
        items.append((s.position, s.name, TEXT_PRIMARY, True,
                      f"({s.position:,})"))

    right = [it for it in items if math.cos(math.radians(ang(it[0]))) >= 0]
    left = [it for it in items if math.cos(math.radians(ang(it[0]))) < 0]

    for side, group in (("r", right), ("l", left)):
        if not group:
            continue
        group = sorted(group, key=lambda it: -xy(it[0], R)[1])
        anchors = [xy(it[0], R + W / 2 + 0.02) for it in group]
        ys = _distribute([a[1] for a in anchors], -1.30, 1.30, 0.098)
        sign = 1 if side == "r" else -1
        text_x = sign * 1.40
        for (pos, label, colour, is_site, coord), (ax0, ay0), ly in zip(
                group, anchors, ys):
            # radial stub, then a straight run to the label column
            rx, ry = xy(pos, R + W / 2 + 0.17)
            ax.plot([ax0, rx, text_x - sign * 0.035],
                    [ay0, ry, ly],
                    color=RULE, lw=0.7, zorder=2,
                    solid_joinstyle="round", solid_capstyle="round")
            txt = f"{label}  {coord}".strip() if coord else label
            ax.text(text_x, ly, txt,
                    ha="left" if side == "r" else "right", va="center",
                    fontsize=T_SMALL if is_site else T_LABEL,
                    fontweight="normal" if is_site else "bold",
                    color=TEXT_SECONDARY if is_site else colour,
                    fontfamily=MONO if is_site else None, zorder=6,
                    linespacing=1.15)

    # --- centre ----------------------------------------------------------
    ax.text(0, 0.085, name, ha="center", va="center", fontsize=T_LABEL + 3.5,
            fontweight="bold", color=TEXT_PRIMARY, zorder=6)
    ax.text(0, -0.065, f"{length:,} bp", ha="center", va="center",
            fontsize=T_LABEL + 1, color=TEXT_SECONDARY, zorder=6)

    legend_for(ax, classes, ncol=6, y=-0.02)
    title_block(fig, number, title, subtitle)
    if note:
        provenance(fig, note)
    return save(fig, outdir, stem)


# ==========================================================================
# Figure: linear expression cassette with translation
# ==========================================================================

def cassette_map(outdir: Path, stem: str, *, segments: list[tuple[str, str, str]],
                 peptide_rows: list[tuple[str, str, str]], number: str,
                 title: str, subtitle: str = "", note: str = "") -> list[Path]:
    """segments: (label, dna, feature_class).

    peptide_rows: (caption, dna, protein). Each row must already be codon
    aligned in the construct's own reading frame -- translating an arbitrary
    slice produces a plausible-looking peptide in the wrong frame, which is
    exactly the error this figure exists to rule out.
    """
    rows = len(peptide_rows)
    fig_h = 4.2 + 1.35 * rows
    fig = plt.figure(figsize=(12.6, fig_h))
    top = (header_height(subtitle) + 0.08) / fig_h
    ax = fig.add_axes([0.045, 0.045, 0.93, 1.0 - 0.045 - top])
    ax.axis("off")
    ax.set_ylim(0, 1.18)
    ax.set_xlim(0, 1)

    total = sum(len(d) for _, d, _ in segments) or 1
    x = 0.0
    classes = set()
    pending: list[tuple[float, str]] = []
    for label, dna, cls in segments:
        w = len(dna) / total
        classes.add(cls)
        ax.add_patch(Rectangle((x + 0.0012, 0.84), max(w - 0.0024, 0.0008),
                               0.13, facecolor=FEATURE_COLORS[cls],
                               edgecolor=SURFACE, lw=1.2))
        bp = f"{len(dna):,} bp"
        # A label only goes inside the block when it demonstrably fits;
        # otherwise it is set above on a leader line rather than clipped.
        if w > 0.012 * (len(label) + 2):
            ax.text(x + w / 2, 0.923, label, ha="center", va="center",
                    fontsize=T_SMALL, color="white", fontweight="bold")
            ax.text(x + w / 2, 0.872, bp, ha="center", va="center",
                    fontsize=T_SMALL - 1.5, color="white", alpha=0.85)
        else:
            pending.append((x + w / 2, f"{label}  ({bp})"))
        x += w

    for i, (cx, text) in enumerate(pending):
        top = 1.02 + 0.07 * (i % 2)
        ax.plot([cx, cx], [0.97, top - 0.018], color=RULE, lw=0.8)
        ha = "left" if cx < 0.5 else "right"
        ax.text(cx + (0.006 if ha == "left" else -0.006), top, text,
                ha=ha, va="bottom", fontsize=T_SMALL - 0.5,
                color=TEXT_PRIMARY)

    # Rows are laid out from the bar downwards with a fixed gap, and the
    # axes spans the whole figure, so the footer can never overrun them.
    gap = 0.70 / max(rows, 1)
    y = 0.70
    for caption, dna, prot in peptide_rows:
        ax.text(0.0, y, caption, ha="left", va="center",
                fontsize=T_SMALL - 0.5, color=TEXT_TERTIARY)
        ax.text(0.0, y - gap * 0.26, dna, ha="left", va="center",
                fontsize=T_MONO, fontfamily=MONO, color=TEXT_PRIMARY)
        ax.text(0.0, y - gap * 0.50, "  ".join(prot), ha="left", va="center",
                fontsize=T_MONO, fontfamily=MONO,
                color=TEXT_SECONDARY, fontweight="bold")
        y -= gap

    legend_for(ax, classes, ncol=7, y=max(y - gap * 0.10, 0.015))
    title_block(fig, number, title, subtitle)
    if note:
        provenance(fig, note)
    return save(fig, outdir, stem)


# ==========================================================================
# Figure: restriction map of a linear insert
# ==========================================================================

def insert_restriction_map(outdir: Path, stem: str, *, length: int,
                           cutters: dict[str, list[int]],
                           non_cutters: list[str], number: str, title: str,
                           subtitle: str = "", note: str = "") -> list[Path]:
    rows = max(len(cutters), 1)
    fig_h = 4.0 + 0.30 * rows
    fig = plt.figure(figsize=(10.4, fig_h))
    top = (header_height(subtitle) + 0.12) / fig_h
    ax = fig.add_axes([0.06, 0.34, 0.90, max(0.30, 1.0 - 0.34 - top)])
    ax.set_xlim(-length * 0.02, length * 1.02)
    ax.set_ylim(-1.0, 0.34 + 0.26 * rows)
    ax.axis("off")

    ax.add_patch(Rectangle((0, -0.12), length, 0.24,
                           facecolor="#eaeaea", edgecolor=BACKBONE, lw=1.0))
    ax.text(length / 2, 0, f"coding sequence · {length:,} bp",
            ha="center", va="center", fontsize=T_SMALL,
            color=TEXT_SECONDARY)

    for pos in range(0, length + 1, max(100, 10 ** (len(str(length)) - 1) // 2)):
        ax.plot([pos, pos], [-0.12, -0.22], color=BACKBONE, lw=0.8)
        ax.text(pos, -0.30, f"{pos:,}", ha="center", va="top",
                fontsize=T_SMALL - 1, color=TEXT_TERTIARY)

    names = sorted(cutters)
    ys = np.linspace(0.34 + 0.26 * (rows - 1), 0.34, max(len(names), 1))
    for name, y in zip(names, ys):
        colour = STATUS["critical"]
        for p in cutters[name]:
            ax.plot([p, p], [0.12, y - 0.045], color=RULE, lw=0.7, zorder=1)
            ax.plot([p], [0.12], marker="v", ms=5, color=colour, zorder=3)
        ax.text(-length * 0.012, y, name, ha="right", va="center",
                fontsize=T_LABEL, color=TEXT_PRIMARY, fontweight="bold")
        # A frequent cutter can have hundreds of sites; writing them all out
        # stretches the saved figure to hundreds of inches under tight bbox.
        sites = cutters[name]
        shown_sites = ", ".join(f"{p:,}" for p in sites[:5])
        if len(sites) > 5:
            shown_sites += f", +{len(sites) - 5} more"
        ax.text(length * 1.012, y,
                f"{len(sites)} site{'s' if len(sites) != 1 else ''}: "
                f"{shown_sites}",
                ha="left", va="center", fontsize=T_SMALL,
                color=colour, fontfamily=MONO)

    if not names:
        ax.text(length / 2, 1.0, "no site for any screened enzyme",
                ha="center", va="center", fontsize=T_LABEL,
                color=STATUS["good"])

    if non_cutters:
        head = (f"No site in the insert \u2014 usable for this design "
                f"({len(non_cutters)} enzymes):")
        fig.text(0.06, 0.20, head, fontsize=T_SMALL, color=TEXT_SECONDARY)
        body = ", ".join(non_cutters[:30])
        if len(non_cutters) > 30:
            body += f", +{len(non_cutters) - 30} more"
        # Wrapped by hand: matplotlib's wrap=True does not constrain the
        # artist's extent, so a long line still widens the saved figure.
        lines = textwrap.wrap(body, width=110)[:3]
        for i, line in enumerate(lines):
            fig.text(0.06, 0.155 - 0.038 * i, line, fontsize=T_SMALL - 0.5,
                     color=STATUS["good"], fontfamily=MONO)

    title_block(fig, number, title, subtitle)
    if note:
        provenance(fig, note)
    return save(fig, outdir, stem)


# ==========================================================================
# Figure: primer map
# ==========================================================================

def primer_map(outdir: Path, stem: str, *, core_len: int,
               forwards: list[dict], reverses: list[dict],
               number: str, title: str, subtitle: str = "",
               note: str = "") -> list[Path]:
    """Base-resolution view of both insert termini.

    Cloning primers are anchored at the coding sequence's ends and differ only
    in how far they reach inward, so a whole-CDS view draws five identical
    rows. Zooming on each terminus is the only scale at which the candidates
    are actually distinguishable.
    """
    n = max(len(forwards), len(reverses))
    fig_h = max(4.4, 2.6 + 0.46 * n)
    fig = plt.figure(figsize=(13.0, fig_h))
    gap = 0.065
    # Reserve bottom 1.12 in (footer at 0.18 in, legend at 0.46 in, x-axis
    # labels above 0.72 in) and header_height(subtitle) + 0.38 in at the top
    # so subplot titles clear the figure subtitle.
    bot = 1.12 / fig_h
    top = (header_height(subtitle) + 0.38) / fig_h
    ax_h = max(0.35, 1.0 - bot - top)
    axL = fig.add_axes([0.055, bot, 0.42, ax_h])
    axR = fig.add_axes([0.055 + 0.42 + gap, bot, 0.42, ax_h])

    span = 46
    max_tail = max([p["tail_len"] for p in forwards + reverses] or [0])

    for ax, rows, is_fwd in ((axL, forwards, True), (axR, reverses, False)):
        if is_fwd:
            lo, hi = -max_tail - 3, span
            ax.add_patch(Rectangle((0, -0.5), span, n + 0.1,
                                   facecolor="#f2f2f2", edgecolor="none",
                                   zorder=0))
            ax.axvline(0, color=TEXT_TERTIARY, lw=1.0, ls=(0, (3, 2)),
                       zorder=1)
            ax.set_title("5' terminus  (start of the coding sequence)",
                         fontsize=T_SMALL, color=TEXT_PRIMARY, pad=10,
                         loc="left")
        else:
            lo, hi = core_len - span, core_len + max_tail + 3
            ax.add_patch(Rectangle((core_len - span, -0.5), span, n + 0.1,
                                   facecolor="#f2f2f2", edgecolor="none",
                                   zorder=0))
            ax.axvline(core_len, color=TEXT_TERTIARY, lw=1.0, ls=(0, (3, 2)),
                       zorder=1)
            ax.set_title("3' terminus  (end of the insert)",
                         fontsize=T_SMALL, color=TEXT_PRIMARY, pad=10,
                         loc="left")

        for i, p in enumerate(rows):
            y = n - 1 - i
            a, t = p["anneal_len"], p["tail_len"]
            if is_fwd:
                ax.add_patch(Rectangle((0, y - 0.17), a, 0.34,
                                       facecolor=SERIES[0], edgecolor="none",
                                       zorder=3))
                if t:
                    ax.add_patch(Rectangle((-t, y - 0.17), t, 0.34,
                                           facecolor=SERIES[7],
                                           edgecolor="none", zorder=3))
                tx = a + 1.5
                ha = "left"
            else:
                ax.add_patch(Rectangle((core_len - a, y - 0.17), a, 0.34,
                                       facecolor=SERIES[1], edgecolor="none",
                                       zorder=3))
                if t:
                    ax.add_patch(Rectangle((core_len, y - 0.17), t, 0.34,
                                           facecolor=SERIES[7],
                                           edgecolor="none", zorder=3))
                tx = core_len - a - 1.5
                ha = "right"
            ax.text(tx, y, f"{p['name']}  {a} nt  ·  Tm {p['tm']:.1f} C",
                    ha=ha, va="center", fontsize=T_SMALL - 1,
                    color=TEXT_SECONDARY, fontfamily=MONO, zorder=4)

        ax.set_xlim(lo, hi)
        ax.set_ylim(-0.7, n - 0.2)
        ax.set_yticks([])
        ax.tick_params(axis="x", labelsize=T_SMALL - 1, colors=TEXT_TERTIARY,
                       length=3)
        ax.set_xlabel("position in the insert (bp)", fontsize=T_SMALL - 1,
                      color=TEXT_TERTIARY)
        for side, sp in ax.spines.items():
            sp.set_visible(side == "bottom")
            if side == "bottom":
                sp.set_color(RULE)

    handles = [Patch(facecolor=SERIES[0], label="forward annealing"),
               Patch(facecolor=SERIES[1], label="reverse annealing"),
               Patch(facecolor=SERIES[7], label="5' cloning tail "
                                                "(not templated)")]
    leg = fig.legend(handles=handles, loc="lower center", ncol=3,
                     frameon=False, fontsize=T_SMALL,
                     bbox_to_anchor=(0.5, 0.46 / fig_h))
    for t in leg.get_texts():
        t.set_color(TEXT_SECONDARY)

    title_block(fig, number, title, subtitle)
    if note:
        provenance(fig, note)
    return save(fig, outdir, stem)


# ==========================================================================
# Figure: simulated agarose gel
# ==========================================================================

LADDER_1KB = [10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 750,
              500, 250]


def simulated_gel(outdir: Path, stem: str, *, lanes: list[tuple[str, list[int]]],
                  number: str, title: str, subtitle: str = "",
                  note: str = "") -> list[Path]:
    """lanes: (lane label, [fragment sizes in bp]). A ladder lane is prepended."""
    all_lanes = [("1 kb ladder", LADDER_1KB)] + lanes
    n = len(all_lanes)
    fig_h = 6.6
    fig = plt.figure(figsize=(1.35 * n + 3.4, fig_h))
    bot = 0.60 / fig_h
    top = (header_height(subtitle) + 0.38) / fig_h
    ax = fig.add_axes([0.16, bot, 0.80, 1.0 - bot - top])

    lo, hi = 200, 12000
    def mig(bp: int) -> float:
        bp = min(max(bp, lo), hi)
        return 1.0 - (math.log10(bp) - math.log10(lo)) / (
            math.log10(hi) - math.log10(lo))

    ax.add_patch(Rectangle((0, 0), n, 1, facecolor="#f4f4f4",
                           edgecolor=RULE, lw=1.0, zorder=0))

    for i, (label, bands) in enumerate(all_lanes):
        is_ladder = i == 0
        for bp in bands:
            y = mig(bp)
            intensity = 0.30 if is_ladder else min(
                0.92, 0.34 + 0.58 * (bp / max(max(bands), 1)))
            ax.add_patch(Rectangle((i + 0.14, y - 0.0055), 0.72, 0.011,
                                   facecolor=TEXT_PRIMARY, alpha=intensity,
                                   edgecolor="none", zorder=2))
            if is_ladder:
                ax.text(i + 0.08, y, f"{bp:,}", ha="right", va="center",
                        fontsize=T_SMALL - 1, color=TEXT_TERTIARY,
                        fontfamily=MONO)
            else:
                ax.text(i + 0.92, y, f"{bp:,}", ha="left", va="center",
                        fontsize=T_SMALL - 0.5, color=TEXT_SECONDARY,
                        fontfamily=MONO)
        ax.text(i + 0.5, 1.025, label, ha="center", va="bottom",
                fontsize=T_SMALL, color=TEXT_PRIMARY, rotation=0)

    # Ladder sizes are written to the left of lane 0, so the axis must
    # extend past it or they collide with the y-axis label.
    ax.set_xlim(-0.62, n)
    ax.set_ylim(1.0, 0.0)
    ax.invert_yaxis()
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_ylabel("migration  (log scale)", fontsize=T_SMALL,
                  color=TEXT_SECONDARY, labelpad=16)

    title_block(fig, number, title, subtitle)
    provenance(fig, note or
               "In-silico prediction. Not evidence of a performed digest.")
    return save(fig, outdir, stem)


# ==========================================================================
# Figure: Sanger coverage
# ==========================================================================

def sanger_coverage(outdir: Path, stem: str, *, construct_len: int,
                    insert_start: int, insert_end: int,
                    reads: list[tuple[str, int, int]], number: str,
                    title: str, subtitle: str = "", note: str = ""
                    ) -> list[Path]:
    fig_h = 3.3 + 0.5 * len(reads)
    fig = plt.figure(figsize=(10.4, fig_h))
    bot = 0.56 / fig_h
    top = (header_height(subtitle) + 0.12) / fig_h
    ax = fig.add_axes([0.13, bot, 0.84, max(0.40, 1.0 - bot - top)])
    lo = max(0, insert_start - 600)
    hi = min(construct_len, insert_end + 600)
    ax.set_xlim(lo, hi)
    ax.set_ylim(-0.9, len(reads) + 0.5)
    ax.axis("off")

    y_top = len(reads)
    ax.add_patch(Rectangle((lo, y_top - 0.12), hi - lo, 0.24,
                           facecolor="#eaeaea", edgecolor=BACKBONE, lw=1.0))
    ax.add_patch(Rectangle((insert_start, y_top - 0.14),
                           insert_end - insert_start, 0.28,
                           facecolor=FEATURE_COLORS["insert"],
                           edgecolor=SURFACE, lw=1.0))
    ax.text((insert_start + insert_end) / 2, y_top, "insert",
            ha="center", va="center", fontsize=T_SMALL, color="white",
            fontweight="bold")

    covered = np.zeros(hi - lo, dtype=bool)
    for i, read in enumerate(reads):
        nm, a, b = read[0], read[1], read[2]
        direction = read[3] if len(read) > 3 else 1
        y = len(reads) - 1 - i
        a2, b2 = max(a, lo), min(b, hi)
        # A reverse read is drawn from its downstream start back towards the
        # insert, so the arrowhead marks where the read ends, not where the
        # span happens to have the larger coordinate.
        x0, dx = (a2, b2 - a2) if direction > 0 else (b2, a2 - b2)
        ax.add_patch(FancyArrow(x0, y, dx, 0, width=0.13,
                                head_width=0.24,
                                head_length=(hi - lo) * 0.012,
                                length_includes_head=True,
                                facecolor=FEATURE_COLORS["promoter"],
                                edgecolor="none"))
        ax.text(lo - (hi - lo) * 0.015, y, nm, ha="right", va="center",
                fontsize=T_LABEL, color=TEXT_PRIMARY)
        covered[max(0, a2 - lo):max(0, b2 - lo)] = True

    gap_lo = insert_start - lo
    gap_hi = insert_end - lo
    uncovered = (~covered[gap_lo:gap_hi]).sum()
    msg = ("insert fully covered" if uncovered == 0
           else f"{uncovered:,} bp of the insert uncovered")
    colour = STATUS["good"] if uncovered == 0 else STATUS["warning"]
    ax.text((lo + hi) / 2, -0.62, msg, ha="center", va="center",
            fontsize=T_LABEL, color=colour, fontweight="bold")

    title_block(fig, number, title, subtitle)
    provenance(fig, note or
               "Predicted read coverage. Not evidence of performed sequencing.")
    return save(fig, outdir, stem)


# ==========================================================================
# Figure: enzyme-pair score chart
# ==========================================================================

def _shorten_reason(reason: str, max_len: int) -> str:
    """Truncate a rejection reason on a word boundary with an ellipsis."""
    s = (reason or "").strip()
    if len(s) <= max_len:
        return s
    cut = s[:max_len].rsplit(" ", 1)[0].rstrip(" ,;:-(")
    if not cut:
        cut = s[:max_len]
    return cut + "…"


def enzyme_score_chart(outdir: Path, stem: str, *, rows: list[dict],
                       number: str, title: str, subtitle: str = "",
                       note: str = "") -> list[Path]:
    """rows: dicts with pair, score, passed(bool), reason (optional: rank,
    requested, out_of_sequence)."""
    in_seq = [r for r in rows if not r.get("out_of_sequence")][:12]
    extra = [r for r in rows if r.get("out_of_sequence")]
    rows = in_seq + extra

    fig_h = 2.0 + 0.44 * len(rows) + (0.45 if extra else 0.0)
    fig = plt.figure(figsize=(9.8, fig_h))
    bot = max(0.16, 0.95 / fig_h)
    top = (header_height(subtitle) + 0.10) / fig_h
    ax_h = max(0.40, 1.0 - bot - top)
    ax = fig.add_axes([0.27 if extra else 0.24, bot, 0.56, ax_h])

    # Assign y positions top-down, leaving an extra gap before any
    # out-of-sequence requested pair so it is visibly separated from top 12.
    ys: list[float] = []
    cur_y = float(len(rows) - 1 + (0.7 if extra else 0.0))
    sep_y: float | None = None
    for idx, r in enumerate(rows):
        if r.get("out_of_sequence") and idx > 0 and sep_y is None:
            cur_y -= 0.7
            sep_y = cur_y + 0.85
        ys.append(cur_y)
        cur_y -= 1.0

    for y, r in zip(ys, rows):
        colour = (FEATURE_COLORS["promoter"] if r["passed"]
                  else "#d8d8d8")
        ax.barh(y, r["score"], height=0.56, color=colour,
                edgecolor=SURFACE, lw=1.0)
        ax.text(r["score"] + 1.2, y, f"{r['score']:.1f}", va="center",
                ha="left", fontsize=T_SMALL, color=TEXT_SECONDARY,
                fontfamily=MONO)
        if not r["passed"]:
            max_chars = max(20, int(r["score"] * 0.65) - 11)
            short_reason = _shorten_reason(r.get("reason", ""), max_chars)
            ax.text(1.5, y, "rejected — " + short_reason, va="center",
                    ha="left", fontsize=T_SMALL - 0.5, color=STATUS["critical"])

    if sep_y is not None:
        ax.axhline(sep_y, color=RULE, lw=1.0, ls=(0, (3, 3)))
        ax.text(1.5, sep_y + 0.08, "outside top 12 (shown at true rank)",
                va="bottom", ha="left", fontsize=T_SMALL - 1.5,
                color=TEXT_TERTIARY, style="italic")

    ylabels = []
    for r in rows:
        lbl = r["pair"]
        if r.get("out_of_sequence") and r.get("rank"):
            lbl = f"#{r['rank']} {lbl}"
        if r.get("requested"):
            lbl = f"{lbl} (requested)"
        ylabels.append(lbl)

    ax.set_yticks(ys)
    ax.set_yticklabels(ylabels, fontsize=T_LABEL, color=TEXT_PRIMARY)
    ax.set_xlim(0, 108)
    ax.set_xlabel("weighted suitability score (0–100)", fontsize=T_SMALL,
                  color=TEXT_SECONDARY)
    ax.grid(axis="x", color=RULE, lw=0.7)
    ax.set_axisbelow(True)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(axis="y", length=0)

    title_block(fig, number, title, subtitle)
    if note:
        provenance(fig, note)
    return save(fig, outdir, stem)
