"""Design system for the Cloning Designer desktop app.

Neutral surfaces, one navy accent, and colour reserved for meaning. The accent
matches the navy used in the generated DOCX report, so the application and its
output read as one product.

Rules this file follows, and that changes to it should keep:

* Exactly one accent colour. Green and red carry status and nothing else, so a
  single FAIL is visible at a glance among twenty PASS rows.
* Hairline borders on flat surfaces. No gradients, no nested cards, no filled
  header bars.
* One control height (32 px) and an 8 px spacing grid.
"""

# --- tokens -----------------------------------------------------------------

_INK = "#121820"          # primary text
_MUTED = "#5A6472"        # secondary text
_FAINT = "#8B95A3"        # tertiary text, eyebrows
_BORDER = "#E3E7ED"       # hairline
_BORDER_STRONG = "#D3D9E2"  # control outlines
_SURFACE = "#FFFFFF"
_SURFACE_ALT = "#FAFBFC"
_CANVAS = "#F5F7FA"
_ACCENT = "#1F3864"
_ACCENT_HOVER = "#2A4A80"
_ACCENT_PRESSED = "#17294A"
_ACCENT_SOFT = "#EDF1F8"

PALETTE = {
    # semantic surface / text
    "canvas": _CANVAS,
    "card_bg": _SURFACE,
    "card_alt": _SURFACE_ALT,
    "border": _BORDER,
    "border_strong": _BORDER_STRONG,
    "ink": _INK,
    "muted": _MUTED,
    "faint": _FAINT,
    # accent
    "primary": _ACCENT,
    "primary_hover": _ACCENT_HOVER,
    "primary_pressed": _ACCENT_PRESSED,
    "primary_soft": _ACCENT_SOFT,
    # status — quiet when things are fine, loud when they are not
    "pass_bg": "transparent",
    "pass_fg": "#15803D",
    "flag_bg": "#FEF3C7",
    "flag_fg": "#92400E",
    "fail_bg": "#FEE2E2",
    "fail_fg": "#B3261E",
    # retained for backwards compatibility with older call sites
    "card_header": _SURFACE,
    "mint": _ACCENT_SOFT,
}

QSS = f"""
QMainWindow, QDialog {{
    background-color: {_CANVAS};
}}

QWidget {{
    font-family: "Segoe UI", "Inter", "Calibri", sans-serif;
    color: {_INK};
    font-size: 9.5pt;
}}

QToolTip {{
    background-color: {_INK};
    color: #FFFFFF;
    border: none;
    border-radius: 4px;
    padding: 5px 8px;
}}

/* ---------- header ---------- */

#HeaderBar {{
    background-color: {_SURFACE};
    border-bottom: 1px solid {_BORDER};
}}

#AppTitle {{
    font-size: 14pt;
    font-weight: 700;
    color: {_INK};
}}

#AppVersion {{
    font-size: 9pt;
    font-weight: 600;
    color: {_FAINT};
}}

#AppSubtitle {{
    font-size: 8.5pt;
    color: {_MUTED};
}}

/* ---------- navigation rail ---------- */

#NavRail {{
    background-color: {_SURFACE};
    border-right: 1px solid {_BORDER};
}}

QPushButton[nav="true"] {{
    text-align: left;
    padding: 9px 14px;
    border: none;
    border-left: 3px solid transparent;
    border-radius: 0px;
    background-color: transparent;
    color: {_MUTED};
    font-size: 9.5pt;
    font-weight: 500;
}}

QPushButton[nav="true"]:hover {{
    background-color: {_SURFACE_ALT};
    color: {_INK};
}}

QPushButton[nav="true"][active="true"] {{
    background-color: {_ACCENT_SOFT};
    border-left: 3px solid {_ACCENT};
    color: {_ACCENT};
    font-weight: 600;
}}

/* ---------- surfaces ---------- */

QFrame[card="true"] {{
    background-color: {_SURFACE};
    border: 1px solid {_BORDER};
    border-radius: 8px;
}}

QFrame[subcard="true"] {{
    background-color: {_SURFACE};
    border: 1px solid {_BORDER};
    border-radius: 6px;
}}

/* Section title: a quiet eyebrow, not a filled bar. */
QLabel[cardHeader="true"] {{
    background-color: transparent;
    border: none;
    padding: 14px 16px 2px 16px;
    font-size: 9pt;
    font-weight: 700;
    color: {_FAINT};
}}

QLabel[subHeader="true"] {{
    font-size: 9pt;
    font-weight: 700;
    color: {_INK};
}}

QLabel[sectionLabel="true"] {{
    font-size: 8.5pt;
    font-weight: 700;
    color: {_MUTED};
    margin-top: 6px;
}}

/* ---------- inputs ---------- */

QLineEdit, QComboBox, QSpinBox {{
    background-color: {_SURFACE};
    border: 1px solid {_BORDER_STRONG};
    border-radius: 6px;
    padding: 0px 10px;
    min-height: 30px;
    selection-background-color: {_ACCENT};
    selection-color: #FFFFFF;
}}

QLineEdit:hover, QComboBox:hover, QSpinBox:hover {{
    border-color: #B9C2CF;
}}

QLineEdit:focus, QComboBox:focus, QSpinBox:focus {{
    border: 1px solid {_ACCENT};
}}

QLineEdit:disabled, QComboBox:disabled, QSpinBox:disabled {{
    background-color: {_SURFACE_ALT};
    color: {_FAINT};
}}

QLineEdit[placeholderText] {{
    color: {_INK};
}}

QPlainTextEdit, QTextEdit {{
    background-color: {_SURFACE_ALT};
    border: 1px solid {_BORDER};
    border-radius: 6px;
    padding: 8px;
    color: {_INK};
    selection-background-color: {_ACCENT};
    selection-color: #FFFFFF;
}}

QComboBox::drop-down {{
    border: none;
    width: 22px;
}}

QComboBox QAbstractItemView {{
    background-color: {_SURFACE};
    border: 1px solid {_BORDER_STRONG};
    border-radius: 6px;
    padding: 4px;
    selection-background-color: {_ACCENT_SOFT};
    selection-color: {_ACCENT};
    outline: none;
}}

/* ---------- buttons ---------- */

QPushButton {{
    background-color: {_SURFACE};
    border: 1px solid {_BORDER_STRONG};
    border-radius: 6px;
    padding: 0px 14px;
    min-height: 30px;
    color: {_INK};
    font-weight: 600;
}}

QPushButton:hover {{
    background-color: {_SURFACE_ALT};
    border-color: #B9C2CF;
}}

QPushButton:pressed {{
    background-color: #EFF2F6;
}}

QPushButton:disabled {{
    color: {_FAINT};
    border-color: {_BORDER};
    background-color: {_SURFACE_ALT};
}}

QPushButton#RunButton {{
    background-color: {_ACCENT};
    color: #FFFFFF;
    border: 1px solid {_ACCENT};
    border-radius: 6px;
    padding: 0px 16px;
    min-height: 38px;
    font-size: 10pt;
    font-weight: 700;
}}

QPushButton#RunButton:hover {{
    background-color: {_ACCENT_HOVER};
    border-color: {_ACCENT_HOVER};
}}

QPushButton#RunButton:pressed {{
    background-color: {_ACCENT_PRESSED};
    border-color: {_ACCENT_PRESSED};
}}

QPushButton#RunButton:disabled {{
    background-color: #9AA6BC;
    border-color: #9AA6BC;
    color: #F0F2F6;
}}

QPushButton#IconSearchBtn {{
    background-color: {_ACCENT};
    color: #FFFFFF;
    border: 1px solid {_ACCENT};
    border-radius: 6px;
    padding: 0px 14px;
    min-height: 30px;
    font-weight: 600;
}}

QPushButton#IconSearchBtn:hover {{
    background-color: {_ACCENT_HOVER};
    border-color: {_ACCENT_HOVER};
}}

/* ---------- choice controls ---------- */

QCheckBox, QRadioButton {{
    spacing: 8px;
    color: {_INK};
    padding: 2px 0px;
}}

QCheckBox::indicator, QRadioButton::indicator {{
    width: 16px;
    height: 16px;
    background-color: {_SURFACE};
    border: 1px solid {_BORDER_STRONG};
}}

QCheckBox::indicator {{
    border-radius: 4px;
}}

QRadioButton::indicator {{
    border-radius: 9px;
}}

QCheckBox::indicator:hover, QRadioButton::indicator:hover {{
    border-color: {_ACCENT};
}}

/* Filled, not ringed: Qt clips border-radius under a thick border, so a 5 px
   accent border on a 16 px box renders as a square. A solid fill stays round
   and is just as unambiguous without needing a glyph asset. */
QCheckBox::indicator:checked {{
    background-color: {_ACCENT};
    border: 1px solid {_ACCENT};
}}

QRadioButton::indicator:checked {{
    background-color: {_ACCENT};
    border: 1px solid {_ACCENT};
}}

QCheckBox::indicator:disabled, QRadioButton::indicator:disabled {{
    background-color: {_SURFACE_ALT};
    border-color: {_BORDER};
}}

/* ---------- tables ---------- */

QTableWidget {{
    background-color: {_SURFACE};
    alternate-background-color: {_SURFACE_ALT};
    border: 1px solid {_BORDER};
    border-radius: 6px;
    gridline-color: transparent;
    selection-background-color: {_ACCENT_SOFT};
    selection-color: {_ACCENT};
    outline: none;
}}

QTableWidget::item {{
    padding: 5px 8px;
    border-bottom: 1px solid {_BORDER};
}}

QTableWidget::item:selected {{
    background-color: {_ACCENT_SOFT};
    color: {_ACCENT};
}}

QHeaderView {{
    background-color: {_SURFACE_ALT};
}}

QHeaderView::section {{
    background-color: {_SURFACE_ALT};
    color: {_MUTED};
    font-weight: 600;
    font-size: 8.5pt;
    padding: 7px 8px;
    border: none;
    border-bottom: 1px solid {_BORDER_STRONG};
}}

QTableCornerButton::section {{
    background-color: {_SURFACE_ALT};
    border: none;
    border-bottom: 1px solid {_BORDER_STRONG};
}}

/* ---------- scroll ---------- */

QScrollArea, QScrollArea > QWidget > QWidget {{
    border: none;
    background-color: transparent;
}}

QScrollBar:vertical {{
    background: transparent;
    width: 10px;
    margin: 0px;
}}

QScrollBar::handle:vertical {{
    background: #CDD4DE;
    border-radius: 5px;
    min-height: 32px;
}}

QScrollBar::handle:vertical:hover {{
    background: #B3BCC9;
}}

QScrollBar:horizontal {{
    background: transparent;
    height: 10px;
    margin: 0px;
}}

QScrollBar::handle:horizontal {{
    background: #CDD4DE;
    border-radius: 5px;
    min-width: 32px;
}}

QScrollBar::handle:horizontal:hover {{
    background: #B3BCC9;
}}

QScrollBar::add-line, QScrollBar::sub-line {{
    width: 0px;
    height: 0px;
}}

QScrollBar::add-page, QScrollBar::sub-page {{
    background: transparent;
}}

/* ---------- misc ---------- */

QProgressBar {{
    border: none;
    border-radius: 3px;
    background-color: {_BORDER};
    height: 6px;
    text-align: center;
    color: transparent;
}}

QProgressBar::chunk {{
    background-color: {_ACCENT};
    border-radius: 3px;
}}

QSplitter::handle {{
    background-color: {_BORDER};
}}
"""
