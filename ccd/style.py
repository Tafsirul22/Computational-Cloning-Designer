"""Figure design system.

One palette, one type scale, one export path, so every figure in the report
reads as a single system. The categorical slots below are the dataviz
reference palette in its validated fixed order:

    node scripts/validate_palette.js "<the eight hexes>" --mode light
    -> lightness band PASS, chroma floor PASS, CVD separation PASS
       (worst adjacent dE 11.8), normal-vision floor PASS (worst 20.5),
       contrast WARN -> relief required.

The contrast WARN is discharged by the relief rule: every feature on every
figure carries a visible text label, so identity is never colour-alone.
Slots are assigned by feature class in fixed order and never cycled.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

# --------------------------------------------------------------------------
# tokens
# --------------------------------------------------------------------------

SURFACE = "#ffffff"
TEXT_PRIMARY = "#191919"
TEXT_SECONDARY = "#666666"
TEXT_TERTIARY = "#9c9c9c"
RULE = "#e3e3e3"
BACKBONE = "#c8c8c8"

# Fixed categorical order. Feature classes claim slots in this order.
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600",
          "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]

FEATURE_COLORS = {
    "promoter":   SERIES[0],   # blue
    "insert":     SERIES[1],   # orange
    "tag":        SERIES[2],   # aqua
    "marker":     SERIES[3],   # yellow
    "origin":     SERIES[4],   # magenta
    "terminator": SERIES[5],   # green
    "regulatory": SERIES[6],   # violet
    "mcs":        SERIES[7],   # red
    "other":      "#8a8a8a",
}

FEATURE_ORDER = ["promoter", "regulatory", "tag", "insert", "mcs",
                 "terminator", "marker", "origin", "other"]

STATUS = {"good": "#008a17", "warning": "#f2a600",
          "serious": "#f47230", "critical": "#d93a3b"}

# Type scale, in points.
T_TITLE = 13
T_SUBTITLE = 9.5
T_LABEL = 8.5
T_SMALL = 7.5
T_MONO = 7.5

MONO = next((f for f in ("DejaVu Sans Mono", "Consolas", "Courier New")
             if any(f == x.name for x in font_manager.fontManager.ttflist)),
            "monospace")


def apply_base_style() -> None:
    plt.rcParams.update({
        "figure.facecolor": SURFACE,
        "axes.facecolor": SURFACE,
        "savefig.facecolor": SURFACE,
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": T_LABEL,
        "axes.edgecolor": RULE,
        "axes.labelcolor": TEXT_SECONDARY,
        "axes.titlecolor": TEXT_PRIMARY,
        "xtick.color": TEXT_SECONDARY,
        "ytick.color": TEXT_SECONDARY,
        "xtick.labelsize": T_SMALL,
        "ytick.labelsize": T_SMALL,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": False,
        "legend.frameon": False,
        "legend.fontsize": T_SMALL,
        "figure.dpi": 110,
        "svg.fonttype": "none",
    })


# Long GenBank notes -> the short canonical label a map should carry.
CANONICAL_LABELS = [
    ("promoter for bacteriophage t7", "T7 promoter"),
    ("transcription terminator for bacteriophage t7", "T7 terminator"),
    ("t7 terminator", "T7 terminator"),
    ("lac repressor binds to the lac operator", "lac operator"),
    ("lac repressor", "lacI"),
    ("laci promoter", "lacI promoter"),
    ("6xhis affinity tag", "6xHis tag"),
    ("his tag", "6xHis tag"),
    ("thrombin recognition and cleavage", "thrombin site"),
    ("ribosome binding", "RBS"),
    ("shine", "RBS"),
    ("f1 bacteriophage origin", "f1 ori"),
    ("high-copy-number cole1", "ori"),
    ("colе1", "ori"),
    ("pbr322", "pBR322 ori"),
    ("confers resistance to kanamycin", "KanR"),
    ("confers resistance to ampicillin", "AmpR"),
    ("aminoglycoside phosphotransferase", "KanR"),
    ("rop protein", "rop"),
    ("multiple cloning", "MCS"),
]


def short_label(name: str, max_len: int = 22) -> str:
    """Turn a verbose GenBank note into a label a reader can scan."""
    s = (name or "").strip()
    low = s.lower()
    for needle, canonical in CANONICAL_LABELS:
        if needle in low:
            return canonical
    s = s.split(";")[0].strip()
    if len(s) <= max_len:
        return s
    cut = s[:max_len].rsplit(" ", 1)[0]
    return (cut or s[:max_len]).rstrip(" ,:-") + "…"


def feature_class(name: str, ftype: str = "") -> str:
    """Map a GenBank feature to a colour class. Deterministic, not guessed.

    The feature *type* is deliberately not searched for the words 'gene' or
    'cds': every gene feature carries them, which previously painted any
    unmatched gene (rop, for one) as the insert.
    """
    s = (name or "").lower()
    t = (ftype or "").lower()
    rules = [
        ("promoter", ("promoter", "-35", "-10")),
        ("terminator", ("terminator",)),
        ("origin", ("origin", "ori", "f1 ", "cole1", "pmb1", "pbr322", "puc")),
        ("marker", ("resistance", "kanr", "ampr", "aph(3", "bla ", "neo",
                    "marker", "chloramphenicol", "phosphotransferase")),
        ("tag", ("his", "tag", "thrombin", "flag", "strep", "gst", "mbp",
                 "sumo", "tev")),
        ("regulatory", ("operator", "lac", "rbs", "ribosome", "shine",
                        "regulatory", "repressor")),
        ("mcs", ("mcs", "multiple cloning", "polylinker")),
        ("insert", ("insert",)),
    ]
    for cls, keys in rules:
        if any(k in s for k in keys):
            return cls
    if t == "rep_origin":
        return "origin"
    if t == "protein_bind":
        return "regulatory"
    return "other"


def header_height(subtitle: str = "") -> float:
    """Height in inches of the top strip occupied by title_block()."""
    return 0.98 if subtitle else 0.70


def title_block(fig, number: str, title: str, subtitle: str = "") -> float:
    """Editorial caption stack: eyebrow, title, subtitle. Stacked rather than
    inline so a long number and a long title can never collide.

    Returns the height in inches of the reserved top header strip.
    """
    # Offsets are in inches, converted to figure fractions, so the stack
    # keeps the same optical spacing whether the figure is 3 inches tall or
    # 12. Fixed fractions collapse the gap on short figures and the subtitle
    # rides up into the title's descenders.
    h = fig.get_figheight()
    x = 0.42 / fig.get_figwidth()
    fig.text(x, 1 - 0.20 / h, number.upper(), ha="left", va="top",
             fontsize=T_SMALL, fontweight="bold", color=TEXT_SECONDARY)
    fig.text(x, 1 - 0.40 / h, title, ha="left", va="top",
             fontsize=T_TITLE, color=TEXT_PRIMARY)
    if subtitle:
        fig.text(x, 1 - 0.74 / h, subtitle, ha="left", va="top",
                 fontsize=T_SUBTITLE, color=TEXT_SECONDARY)
    return header_height(subtitle)


def provenance(fig, text: str) -> None:
    fig.text(0.42 / fig.get_figwidth(), 0.18 / fig.get_figheight(), text,
             ha="left", va="bottom", fontsize=T_SMALL - 0.5,
             color=TEXT_TERTIARY)


def save(fig, outdir: Path, stem: str, formats=("png", "svg")) -> list[Path]:
    """Export at print resolution and as vector."""
    outdir.mkdir(parents=True, exist_ok=True)
    written = []
    for fmt in formats:
        p = outdir / f"{stem}.{fmt}"
        fig.savefig(p, format=fmt, dpi=300 if fmt == "png" else None,
                    bbox_inches="tight", pad_inches=0.18,
                    facecolor=SURFACE)
        written.append(p)
    plt.close(fig)
    return written


def legend_for(ax, classes, loc="lower center", ncol=5, y=-0.06):
    """Class legend. Direct labels still carry identity; this is the index."""
    from matplotlib.patches import Patch
    seen, handles = set(), []
    for c in FEATURE_ORDER:
        if c in classes and c not in seen:
            seen.add(c)
            handles.append(Patch(facecolor=FEATURE_COLORS[c], edgecolor="none",
                                 label=c.replace("_", " ")))
    if handles:
        ax.legend(handles=handles, loc=loc, ncol=ncol,
                  bbox_to_anchor=(0.5, y), fontsize=T_SMALL,
                  handlelength=1.1, handleheight=0.8, columnspacing=1.4,
                  labelcolor=TEXT_SECONDARY)
