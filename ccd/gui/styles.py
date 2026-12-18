"""Soft Blue & Green theme matching the Cloning Designer UI template."""

PALETTE = {
    "cyan": "#86DFE9",
    "aqua": "#A4EFF4",
    "ivory": "#FDFFF0",
    "mint": "#D6F2C7",
    "sage": "#BDEDAD",
    "leaf": "#AAE0A6",
    "primary": "#2E7D32",
    "primary_hover": "#256628",
    "primary_pressed": "#1B5E20",
    "card_bg": "#FFFFFF",
    "card_header": "#E6F6E8",
    "border": "#CFE8D5",
    "ink": "#1B2A22",
    "muted": "#52685C",
    "pass_bg": "#D6F2C7",
    "pass_fg": "#1B5E20",
    "flag_bg": "#FFF3CD",
    "flag_fg": "#856404",
    "fail_bg": "#FDE2E1",
    "fail_fg": "#9B1C1C",
}

QSS = f"""
QMainWindow {{
    background: qlineargradient(
        x1:0, y1:0, x2:1, y2:1,
        stop:0 {PALETTE['ivory']},
        stop:0.55 #F3FBF4,
        stop:1 #E0F5EE
    );
}}

QWidget {{
    font-family: "Segoe UI", "Calibri", sans-serif;
    color: {PALETTE['ink']};
    font-size: 10pt;
}}

#HeaderBar {{
    background-color: #FFFFFF;
    border-bottom: 1px solid {PALETTE['border']};
}}

#AppTitle {{
    font-size: 15pt;
    font-weight: 700;
    color: {PALETTE['ink']};
}}

#AppVersion {{
    font-size: 11pt;
    color: {PALETTE['muted']};
    font-weight: 500;
}}

#AppSubtitle {{
    font-size: 9pt;
    color: {PALETTE['muted']};
}}

#NavRail {{
    background-color: rgba(255, 255, 255, 0.85);
    border-right: 1px solid {PALETTE['border']};
}}

QPushButton[nav="true"] {{
    text-align: left;
    padding: 10px 14px;
    border-radius: 8px;
    border: none;
    background-color: transparent;
    color: {PALETTE['ink']};
    font-size: 10.5pt;
    font-weight: 500;
}}

QPushButton[nav="true"]:hover {{
    background-color: #EDF9EC;
}}

QPushButton[nav="true"][active="true"] {{
    background-color: {PALETTE['mint']};
    color: {PALETTE['primary_pressed']};
    font-weight: 700;
}}

QFrame[card="true"] {{
    background-color: {PALETTE['card_bg']};
    border: 1px solid {PALETTE['border']};
    border-radius: 10px;
}}

QFrame[subcard="true"] {{
    background-color: #FAFCFA;
    border: 1px solid {PALETTE['border']};
    border-radius: 8px;
}}

QLabel[cardHeader="true"] {{
    background-color: {PALETTE['card_header']};
    border-top-left-radius: 9px;
    border-top-right-radius: 9px;
    border-bottom: 1px solid {PALETTE['border']};
    padding: 8px 12px;
    font-size: 11pt;
    font-weight: 700;
    color: {PALETTE['ink']};
}}

QLabel[subHeader="true"] {{
    font-size: 9.5pt;
    font-weight: 700;
    color: {PALETTE['ink']};
}}

QLabel[sectionLabel="true"] {{
    font-size: 9.5pt;
    font-weight: 700;
    color: {PALETTE['ink']};
    margin-top: 4px;
}}

QLineEdit, QComboBox, QSpinBox {{
    background-color: #FFFFFF;
    border: 1px solid #C2DEC9;
    border-radius: 6px;
    padding: 5px 8px;
    min-height: 22px;
}}

QLineEdit:focus, QComboBox:focus, QSpinBox:focus {{
    border: 1.5px solid {PALETTE['primary']};
}}

QPushButton {{
    background-color: #FFFFFF;
    border: 1px solid #C2DEC9;
    border-radius: 6px;
    padding: 6px 12px;
    font-weight: 600;
}}

QPushButton:hover {{
    background-color: #F0FAF1;
    border-color: {PALETTE['primary']};
}}

QPushButton#RunButton {{
    background-color: {PALETTE['primary']};
    color: #FFFFFF;
    border: none;
    border-radius: 8px;
    padding: 10px 16px;
    font-size: 11pt;
    font-weight: 700;
}}

QPushButton#RunButton:hover {{
    background-color: {PALETTE['primary_hover']};
}}

QPushButton#RunButton:pressed {{
    background-color: {PALETTE['primary_pressed']};
}}

QPushButton#RunButton:disabled {{
    background-color: #9CC7A0;
}}

QPushButton#IconSearchBtn {{
    background-color: {PALETTE['primary']};
    color: #FFFFFF;
    border: none;
    border-radius: 6px;
    padding: 5px 10px;
    font-weight: 700;
}}

QPushButton#IconSearchBtn:hover {{
    background-color: {PALETTE['primary_hover']};
}}

QCheckBox, QRadioButton {{
    spacing: 7px;
}}

QCheckBox::indicator, QRadioButton::indicator {{
    width: 15px;
    height: 15px;
}}

QTableWidget {{
    background-color: #FFFFFF;
    border: 1px solid {PALETTE['border']};
    border-radius: 6px;
    gridline-color: #E6F0E8;
    selection-background-color: {PALETTE['mint']};
    selection-color: {PALETTE['ink']};
}}

QHeaderView::section {{
    background-color: {PALETTE['card_header']};
    color: {PALETTE['ink']};
    font-weight: 700;
    padding: 5px 8px;
    border: none;
    border-right: 1px solid {PALETTE['border']};
    border-bottom: 1px solid {PALETTE['border']};
}}

QScrollArea, QScrollArea > QWidget > QWidget {{
    border: none;
    background-color: #FFFFFF;
}}
"""
