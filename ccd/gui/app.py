"""PySide6 desktop application for Computational Cloning Designer."""

from __future__ import annotations

import json
import os
import subprocess
import sys
import traceback
from pathlib import Path

from PySide6.QtCore import QObject, Qt, QThread, Signal
from PySide6.QtGui import QFont, QIcon, QPixmap
from PySide6.QtWidgets import (
    QApplication,
    QButtonGroup,
    QCheckBox,
    QComboBox,
    QFileDialog,
    QFrame,
    QGridLayout,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QPlainTextEdit,
    QLineEdit,
    QMainWindow,
    QMessageBox,
    QPushButton,
    QRadioButton,
    QScrollArea,
    QSpinBox,
    QStackedWidget,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ccd import __version__, pipeline
from ccd.agent_brief import AGENT_BRIEF
from ccd.inputs import CloningRequest
from ccd.gui.styles import PALETTE, QSS


def _resource_root() -> Path:
    if getattr(sys, "frozen", False) and hasattr(sys, "_MEIPASS"):
        return Path(sys._MEIPASS)
    return Path(__file__).resolve().parents[2]


def _default_outdir() -> str:
    docs = Path.home() / "Documents"
    base = docs if docs.exists() else Path.home()
    return str(base / "CloningDesigner_Output")


def _asset_path(name: str) -> Path:
    p = Path(__file__).resolve().parent / "assets" / name
    if p.exists():
        return p
    return _resource_root() / "ccd" / "gui" / "assets" / name


def _fixtures_dir() -> Path:
    return _resource_root() / "tests" / "marker" / "fixtures"


class _PipelineWorker(QObject):
    progress = Signal(str)
    finished = Signal(dict)
    failed = Signal(str)

    def __init__(self, req: CloningRequest) -> None:
        super().__init__()
        self.req = req

    def run(self) -> None:
        try:
            res = pipeline.run(
                self.req,
                progress=lambda msg: self.progress.emit(str(msg).strip()),
            )
            ctx_path = Path(res["outdir"]) / "analysis" / "run_context.json"
            if ctx_path.exists():
                res["context"] = json.loads(ctx_path.read_text(encoding="utf-8"))
            self.finished.emit(res)
        except Exception:  # noqa: BLE001
            self.failed.emit(traceback.format_exc())


def _make_card(title: str = "") -> tuple[QFrame, QVBoxLayout]:
    card = QFrame()
    card.setProperty("card", True)
    layout = QVBoxLayout(card)
    layout.setContentsMargins(0, 0, 0, 10)
    layout.setSpacing(8)
    if title:
        hdr = QLabel(title)
        hdr.setProperty("cardHeader", True)
        layout.addWidget(hdr)
    return card, layout


def _make_pill(text: str, status: str = "PASS") -> QLabel:
    lbl = QLabel(text)
    lbl.setAlignment(Qt.AlignCenter)
    # A passing check is the expected case, so it stays quiet: no fill, no
    # border. Only FLAG and FAIL are given a filled badge, which is what makes
    # one bad row findable in a list of twenty good ones.
    if status == "PASS":
        lbl.setStyleSheet(
            f"background-color: transparent; color: {PALETTE['pass_fg']}; "
            f"font-weight: 600; padding: 3px 6px; font-size: 8.5pt;"
        )
        return lbl
    if status == "FLAG":
        bg, fg = PALETTE["flag_bg"], PALETTE["flag_fg"]
    else:
        bg, fg = PALETTE["fail_bg"], PALETTE["fail_fg"]
    lbl.setStyleSheet(
        f"background-color: {bg}; color: {fg}; font-weight: 700; "
        f"border-radius: 4px; padding: 3px 10px; font-size: 8.5pt;"
    )
    return lbl


def _populate_table(table: QTableWidget, rows: list[dict],
                    columns: list[str] | None = None,
                    headers: list[str] | None = None) -> None:
    table.clear()
    if not rows:
        table.setRowCount(0)
        table.setColumnCount(0)
        return
    cols = columns or list(rows[0].keys())
    hdrs = headers or [c.replace("_", " ").title() for c in cols]
    table.setColumnCount(len(cols))
    table.setHorizontalHeaderLabels(hdrs)
    table.setRowCount(len(rows))
    mono = QFont("Consolas")
    mono.setStyleHint(QFont.Monospace)
    mono.setPointSize(9)
    seq_cols: set[int] = set()
    for r_idx, row in enumerate(rows):
        for c_idx, col in enumerate(cols):
            val = row.get(col, "")
            text = str(val)
            item = QTableWidgetItem(text)
            item.setFlags(item.flags() & ~Qt.ItemIsEditable)
            # Nucleotide and residue strings only line up in a fixed-pitch
            # font, and lining up is how you spot a frameshift by eye.
            if len(text) >= 12 and set(text.upper()) <= set("ACGTUNRYKMSWBDHV|"):
                item.setFont(mono)
                seq_cols.add(c_idx)
            table.setItem(r_idx, c_idx, item)
    header = table.horizontalHeader()
    header.setSectionResizeMode(QHeaderView.ResizeToContents)
    # Hand the slack to the sequence column, whose width is bounded, rather
    # than to the last column (often a two-digit number). Columns holding
    # URLs or checksums are left alone: they are long enough that stretching
    # them only pushes later columns out of view.
    if seq_cols:
        header.setStretchLastSection(False)
        header.setSectionResizeMode(max(seq_cols), QHeaderView.Stretch)
    else:
        header.setStretchLastSection(True)


class CloningDesignerWindow(QMainWindow):
    def __init__(self) -> None:
        super().__init__()
        self.setWindowTitle(f"Cloning Designer v{__version__}")
        self.resize(1240, 780)
        self.setMinimumSize(1020, 680)

        icon_p = _asset_path("icon.png")
        if icon_p.exists():
            self.setWindowIcon(QIcon(str(icon_p)))

        self._last_result: dict | None = None
        self._thread: QThread | None = None
        self._worker: _PipelineWorker | None = None
        self._nav_buttons: list[QPushButton] = []

        self._build_ui()
        self.setStyleSheet(QSS)
        self._load_bte401_preset(quiet=True)

    # ------------------------------------------------------------------
    # UI Construction
    # ------------------------------------------------------------------

    def _build_ui(self) -> None:
        root = QWidget()
        self.setCentralWidget(root)
        outer = QVBoxLayout(root)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(0)

        outer.addWidget(self._build_header())

        body = QHBoxLayout()
        body.setContentsMargins(0, 0, 0, 0)
        body.setSpacing(0)
        outer.addLayout(body, 1)

        body.addWidget(self._build_nav_rail())

        content = QHBoxLayout()
        content.setContentsMargins(14, 14, 14, 14)
        content.setSpacing(14)
        body.addLayout(content, 1)

        content.addWidget(self._build_setup_panel())

        self.stack = QStackedWidget()
        self.stack.addWidget(self._build_overview_page())
        self.stack.addWidget(self._build_enzymes_page())
        self.stack.addWidget(self._build_primers_page())
        self.stack.addWidget(self._build_construct_page())
        self.stack.addWidget(self._build_expression_page())
        self.stack.addWidget(self._build_reports_page())
        content.addWidget(self.stack, 1)

        self._switch_tab(0)

    def _build_header(self) -> QFrame:
        bar = QFrame()
        bar.setObjectName("HeaderBar")
        bar.setFixedHeight(64)
        lay = QHBoxLayout(bar)
        lay.setContentsMargins(16, 8, 16, 8)
        lay.setSpacing(12)

        logo = QLabel()
        icon_p = _asset_path("icon.png")
        if icon_p.exists():
            logo.setPixmap(QPixmap(str(icon_p)).scaled(
                40, 40, Qt.KeepAspectRatio, Qt.SmoothTransformation))
        lay.addWidget(logo)

        title_box = QVBoxLayout()
        title_box.setSpacing(0)
        top_row = QHBoxLayout()
        top_row.setSpacing(8)
        t = QLabel("Cloning Designer")
        t.setObjectName("AppTitle")
        v = QLabel(f"v{__version__}")
        v.setObjectName("AppVersion")
        top_row.addWidget(t)
        top_row.addWidget(v)
        top_row.addStretch()
        sub = QLabel("Computational Cloning & Construct Design")
        sub.setObjectName("AppSubtitle")
        title_box.addLayout(top_row)
        title_box.addWidget(sub)
        lay.addLayout(title_box)

        lay.addStretch()

        btn_preset = QPushButton("Load BTE401 Example")
        btn_preset.clicked.connect(lambda: self._load_bte401_preset(quiet=False))
        btn_load_cfg = QPushButton("Load Config...")
        btn_load_cfg.clicked.connect(self._load_config_dialog)
        btn_save_cfg = QPushButton("Save Config...")
        btn_save_cfg.clicked.connect(self._save_config_dialog)
        lay.addWidget(btn_preset)
        lay.addWidget(btn_load_cfg)
        lay.addWidget(btn_save_cfg)
        return bar

    def _build_nav_rail(self) -> QFrame:
        rail = QFrame()
        rail.setObjectName("NavRail")
        rail.setFixedWidth(156)
        lay = QVBoxLayout(rail)
        lay.setContentsMargins(10, 14, 10, 14)
        lay.setSpacing(6)

        tabs = [
            ("Project", "Overview & validation"),
            ("Enzymes", "Ranked enzyme pairs"),
            ("Primers", "Primer candidates & tails"),
            ("Construct", "Cassette & insert map"),
            ("Expression", "Host CAI & codon QC"),
            ("Reports", "DOCX, ZIP & provenance"),
        ]
        for idx, (label, tip) in enumerate(tabs):
            b = QPushButton(label)
            b.setProperty("nav", True)
            b.setToolTip(tip)
            b.clicked.connect(lambda _=False, i=idx: self._switch_tab(i))
            lay.addWidget(b)
            self._nav_buttons.append(b)
        lay.addStretch()
        return rail

    def _build_setup_panel(self) -> QFrame:
        card, lay = _make_card("Project Setup")
        card.setFixedWidth(348)

        inner = QWidget()
        form = QVBoxLayout(inner)
        form.setContentsMargins(12, 4, 12, 6)
        form.setSpacing(7)

        # Target Gene
        lbl_gene = QLabel("Target Gene (Insert)")
        lbl_gene.setProperty("sectionLabel", True)
        form.addWidget(lbl_gene)

        gene_row = QHBoxLayout()
        gene_row.setSpacing(6)
        self.ed_accession = QLineEdit()
        self.ed_accession.setPlaceholderText(
            "leave blank to look it up from the gene symbol and organism")
        btn_acc = QPushButton("Fetch")
        btn_acc.setObjectName("IconSearchBtn")
        btn_acc.setToolTip(
            "Optional. With this blank, the gene symbol and organism above "
            "are used to fetch a curated RefSeq mRNA.")
        btn_acc.clicked.connect(lambda: self.ed_accession.setFocus())
        gene_row.addWidget(self.ed_accession, 1)
        gene_row.addWidget(btn_acc)
        form.addLayout(gene_row)

        or_lbl = QLabel("or")
        or_lbl.setAlignment(Qt.AlignCenter)
        or_lbl.setStyleSheet(f"color: {PALETTE['muted']}; font-size: 9pt;")
        form.addWidget(or_lbl)

        btn_browse_gene = QPushButton("Browse (FASTA / GB / GBK / EMBL)")
        btn_browse_gene.clicked.connect(self._browse_gene)
        form.addWidget(btn_browse_gene)

        sym_row = QHBoxLayout()
        sym_row.setSpacing(6)
        self.ed_gene_symbol = QLineEdit()
        self.ed_gene_symbol.setPlaceholderText("Gene symbol (e.g. TMEM43)")
        self.ed_cds_span = QLineEdit()
        self.ed_cds_span.setPlaceholderText("CDS span (auto)")
        sym_row.addWidget(self.ed_gene_symbol, 1)
        sym_row.addWidget(self.ed_cds_span, 1)
        form.addLayout(sym_row)

        # Vector
        lbl_vec = QLabel("Vector (Backbone)")
        lbl_vec.setProperty("sectionLabel", True)
        form.addWidget(lbl_vec)

        vec_row = QHBoxLayout()
        vec_row.setSpacing(6)
        self.ed_vector = QLineEdit()
        self.ed_vector.setPlaceholderText(".dna, .gb, .fasta, or accession")
        btn_browse_vec = QPushButton("...")
        btn_browse_vec.setFixedWidth(40)
        btn_browse_vec.setToolTip("Browse vector file (.dna, .gb, .gbk, .fasta, .embl)")
        btn_browse_vec.clicked.connect(self._browse_vector)
        vec_row.addWidget(self.ed_vector, 1)
        vec_row.addWidget(btn_browse_vec)
        form.addLayout(vec_row)

        # Strategy
        lbl_strat = QLabel("Cloning Strategy")
        lbl_strat.setProperty("sectionLabel", True)
        form.addWidget(lbl_strat)

        self.rb_restriction = QRadioButton("Restriction Cloning")
        self.rb_overlap = QRadioButton("Overlap Assembly")
        self.rb_restriction.setChecked(True)
        strat_grp = QButtonGroup(self)
        strat_grp.addButton(self.rb_restriction)
        strat_grp.addButton(self.rb_overlap)
        self.rb_restriction.toggled.connect(self._toggle_strategy_fields)

        form.addWidget(self.rb_restriction)

        self.restriction_box = QWidget()
        rlay = QHBoxLayout(self.restriction_box)
        rlay.setContentsMargins(20, 0, 0, 0)
        rlay.setSpacing(6)
        rlay.addWidget(QLabel("Enzymes"))
        self.ed_enzymes = QLineEdit()
        self.ed_enzymes.setPlaceholderText("auto (e.g. NdeI, XhoI)")
        rlay.addWidget(self.ed_enzymes, 1)
        form.addWidget(self.restriction_box)

        form.addWidget(self.rb_overlap)

        self.overlap_box = QWidget()
        olay = QHBoxLayout(self.overlap_box)
        olay.setContentsMargins(20, 0, 0, 0)
        olay.setSpacing(6)
        self.cmb_overlap_engine = QComboBox()
        self.cmb_overlap_engine.addItems(["gibson", "infusion", "lic", "user"])
        self.spn_homology = QSpinBox()
        self.spn_homology.setRange(8, 60)
        self.spn_homology.setValue(20)
        self.spn_homology.setSuffix(" nt")
        olay.addWidget(self.cmb_overlap_engine, 1)
        olay.addWidget(self.spn_homology)
        form.addWidget(self.overlap_box)
        self.overlap_box.setVisible(False)

        # Intent & Host
        lbl_intent = QLabel("Intent & Host")
        lbl_intent.setProperty("sectionLabel", True)
        form.addWidget(lbl_intent)

        self.chk_ntag = QCheckBox("N-terminal tag (N-tag)")
        self.chk_ctag = QCheckBox("C-terminal tag (C-tag)")
        self.chk_stop = QCheckBox("Keep stop codon")
        self.chk_ntag.setChecked(True)
        self.chk_ctag.setChecked(True)
        form.addWidget(self.chk_ntag)
        form.addWidget(self.chk_ctag)
        form.addWidget(self.chk_stop)

        host_row = QHBoxLayout()
        host_row.setSpacing(6)
        host_row.addWidget(QLabel("Host"))
        self.cmb_host = QComboBox()
        self.cmb_host.setEditable(True)
        self.cmb_host.addItems([
            "Escherichia coli BL21(DE3)",
            "Escherichia coli DH5-alpha",
            "Saccharomyces cerevisiae",
            "Homo sapiens (HEK293)",
        ])
        host_row.addWidget(self.cmb_host, 1)
        form.addLayout(host_row)

        form.addSpacing(6)
        self.btn_run = QPushButton("▶  Run Design")
        self.btn_run.setObjectName("RunButton")
        self.btn_run.clicked.connect(self._run_design)
        form.addWidget(self.btn_run)

        self.lbl_status = QLabel("Ready.")
        self.lbl_status.setWordWrap(True)
        self.lbl_status.setStyleSheet(f"color: {PALETTE['muted']}; font-size: 8.5pt;")
        form.addWidget(self.lbl_status)

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        scroll.setWidget(inner)
        lay.addWidget(scroll, 1)
        return card

    def _build_overview_page(self) -> QWidget:
        page = QWidget()
        lay = QVBoxLayout(page)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(12)

        # Overview card
        ov_card, ov_lay = _make_card("Overview")
        ov_grid = QHBoxLayout()
        ov_grid.setContentsMargins(12, 4, 12, 6)
        ov_grid.setSpacing(10)

        # Vector Before subcard
        c_before = QFrame()
        c_before.setProperty("subcard", True)
        b_lay = QVBoxLayout(c_before)
        b_hdr = QLabel("Vector (Before Cloning)")
        b_hdr.setProperty("subHeader", True)
        self.lbl_fig_before = QLabel("Run a design to render plasmid map.")
        self.lbl_fig_before.setAlignment(Qt.AlignCenter)
        self.lbl_fig_before.setMinimumSize(260, 300)
        b_lay.addWidget(b_hdr)
        b_lay.addWidget(self.lbl_fig_before, 1)

        # Construct After subcard
        c_after = QFrame()
        c_after.setProperty("subcard", True)
        a_lay = QVBoxLayout(c_after)
        a_hdr = QLabel("Construct (After Cloning)")
        a_hdr.setProperty("subHeader", True)
        self.lbl_fig_after = QLabel("Run a design to render recombinant map.")
        self.lbl_fig_after.setAlignment(Qt.AlignCenter)
        self.lbl_fig_after.setMinimumSize(260, 300)
        a_lay.addWidget(a_hdr)
        a_lay.addWidget(self.lbl_fig_after, 1)

        # Design Summary subcard
        c_sum = QFrame()
        c_sum.setProperty("subcard", True)
        c_sum.setFixedWidth(236)
        s_lay = QVBoxLayout(c_sum)
        s_lay.setSpacing(8)
        s_hdr = QLabel("Design Summary")
        s_hdr.setProperty("subHeader", True)
        s_lay.addWidget(s_hdr)

        self.lbl_sum_pair = QLabel("—")
        self.lbl_sum_pair.setStyleSheet(
            f"font-weight: 700; font-size: 10.5pt; color: {PALETTE['primary_pressed']};")
        self.lbl_sum_pair.setWordWrap(True)
        s_lay.addWidget(self.lbl_sum_pair)

        s_lay.addWidget(QLabel("Construct size"))
        self.lbl_sum_size = QLabel("—")
        self.lbl_sum_size.setStyleSheet("font-size: 14pt; font-weight: 700;")
        s_lay.addWidget(self.lbl_sum_size)

        s_lay.addWidget(QLabel("CAI (expression host)"))
        self.lbl_sum_cai = _make_pill("—", "PASS")
        s_lay.addWidget(self.lbl_sum_cai)

        frame_row = QHBoxLayout()
        frame_row.addWidget(QLabel("Reading frame"))
        self.lbl_sum_frame = _make_pill("—", "PASS")
        frame_row.addWidget(self.lbl_sum_frame)
        s_lay.addLayout(frame_row)
        s_lay.addStretch()

        ov_grid.addWidget(c_before, 1)
        ov_grid.addWidget(c_after, 1)
        ov_grid.addWidget(c_sum)
        ov_lay.addLayout(ov_grid, 1)
        lay.addWidget(ov_card, 3)

        # Validation card
        val_card, val_lay = _make_card("Validation")
        self.val_grid = QGridLayout()
        self.val_grid.setContentsMargins(14, 6, 14, 8)
        self.val_grid.setHorizontalSpacing(18)
        self.val_grid.setVerticalSpacing(8)
        val_lay.addLayout(self.val_grid)
        lay.addWidget(val_card, 1)

        # Action bar
        act = QHBoxLayout()
        act.addStretch()
        self.btn_open_folder = QPushButton("Open Output Folder")
        self.btn_open_folder.clicked.connect(self._open_output_folder)
        self.btn_open_folder.setEnabled(False)
        self.btn_open_docx = QPushButton("Open DOCX Report")
        self.btn_open_docx.clicked.connect(self._open_docx_report)
        self.btn_open_docx.setEnabled(False)
        act.addWidget(self.btn_open_folder)
        act.addWidget(self.btn_open_docx)
        lay.addLayout(act)

        return page

    def _build_enzymes_page(self) -> QWidget:
        card, lay = _make_card("Restriction Enzyme Screening & Ranking")
        inner = QVBoxLayout()
        inner.setContentsMargins(12, 4, 12, 6)
        inner.setSpacing(8)
        self.lbl_fig_enzymes = QLabel("No enzyme chart generated yet.")
        self.lbl_fig_enzymes.setAlignment(Qt.AlignCenter)
        self.lbl_fig_enzymes.setMinimumHeight(300)
        self.tbl_enzymes = QTableWidget()
        inner.addWidget(self.lbl_fig_enzymes)
        inner.addWidget(self.tbl_enzymes, 1)
        lay.addLayout(inner, 1)
        return card

    def _build_primers_page(self) -> QWidget:
        card, lay = _make_card("Primer Candidates & Final Cloning Primers")
        inner = QVBoxLayout()
        inner.setContentsMargins(12, 4, 12, 6)
        inner.setSpacing(8)
        self.lbl_fig_primers = QLabel("No primer map generated yet.")
        self.lbl_fig_primers.setAlignment(Qt.AlignCenter)
        self.lbl_fig_primers.setMinimumHeight(260)
        self.tbl_final_primers = QTableWidget()
        self.tbl_primer_pairs = QTableWidget()
        inner.addWidget(self.lbl_fig_primers)
        inner.addWidget(QLabel("Final Primers (5'->3')"))
        inner.addWidget(self.tbl_final_primers, 1)
        inner.addWidget(QLabel("Top Primer Pairings"))
        inner.addWidget(self.tbl_primer_pairs, 1)
        lay.addLayout(inner, 1)
        return card

    def _build_construct_page(self) -> QWidget:
        card, lay = _make_card("Expression Cassette & Construct Checks")
        inner = QVBoxLayout()
        inner.setContentsMargins(12, 4, 12, 6)
        inner.setSpacing(8)
        self.lbl_fig_cassette = QLabel("No cassette map generated yet.")
        self.lbl_fig_cassette.setAlignment(Qt.AlignCenter)
        self.lbl_fig_cassette.setMinimumHeight(300)
        self.tbl_construct_checks = QTableWidget()
        inner.addWidget(self.lbl_fig_cassette)
        inner.addWidget(self.tbl_construct_checks, 1)
        lay.addLayout(inner, 1)
        return card

    def _build_expression_page(self) -> QWidget:
        card, lay = _make_card("Host Expression Feasibility & Codon Usage")
        inner = QVBoxLayout()
        inner.setContentsMargins(12, 4, 12, 6)
        inner.setSpacing(8)
        self.tbl_expression = QTableWidget()
        self.lbl_expr_notes = QLabel("")
        self.lbl_expr_notes.setWordWrap(True)
        inner.addWidget(self.tbl_expression, 1)
        inner.addWidget(self.lbl_expr_notes)
        lay.addLayout(inner, 1)
        return card

    def _build_reports_page(self) -> QWidget:
        page = QWidget()
        page_lay = QVBoxLayout(page)
        page_lay.setContentsMargins(0, 0, 0, 0)
        page_lay.setSpacing(12)

        card, lay = _make_card("Generated Package, Report & Data Provenance")
        inner = QVBoxLayout()
        inner.setContentsMargins(12, 4, 12, 6)
        inner.setSpacing(10)
        self.lbl_package_paths = QLabel("Run a design to generate the DOCX report and ZIP archive.")
        self.lbl_package_paths.setWordWrap(True)
        self.tbl_provenance = QTableWidget()
        inner.addWidget(self.lbl_package_paths)
        inner.addWidget(self.tbl_provenance, 1)

        btn_row = QHBoxLayout()
        b1 = QPushButton("Open Output Folder")
        b1.clicked.connect(self._open_output_folder)
        b2 = QPushButton("Open DOCX Report")
        b2.clicked.connect(self._open_docx_report)
        btn_row.addStretch()
        btn_row.addWidget(b1)
        btn_row.addWidget(b2)
        inner.addLayout(btn_row)
        lay.addLayout(inner, 1)
        page_lay.addWidget(card, 1)
        page_lay.addWidget(self._build_agent_brief_card())
        return page

    def _build_agent_brief_card(self) -> QFrame:
        card, lay = _make_card("Using this app with an AI agent")
        inner = QVBoxLayout()
        inner.setContentsMargins(12, 4, 12, 6)
        inner.setSpacing(8)

        blurb = QLabel(
            "Copy this and paste it to your AI assistant. It explains what this "
            "app expects, how to read its output, and the mistakes it cannot "
            "catch for you \u2014 so the assistant can help you use it properly."
        )
        blurb.setWordWrap(True)
        blurb.setStyleSheet(f"color: {PALETTE['muted']};")
        inner.addWidget(blurb)

        self.txt_agent_brief = QPlainTextEdit()
        self.txt_agent_brief.setPlainText(AGENT_BRIEF)
        self.txt_agent_brief.setReadOnly(True)
        self.txt_agent_brief.setFixedHeight(190)
        mono = QFont("Consolas")
        mono.setStyleHint(QFont.Monospace)
        mono.setPointSize(9)
        self.txt_agent_brief.setFont(mono)
        self.txt_agent_brief.setLineWrapMode(QPlainTextEdit.NoWrap)
        inner.addWidget(self.txt_agent_brief)

        row = QHBoxLayout()
        self.lbl_copy_hint = QLabel("")
        self.lbl_copy_hint.setStyleSheet(
            f"color: {PALETTE['pass_fg']}; font-weight: 600;")
        row.addWidget(self.lbl_copy_hint)
        row.addStretch()
        btn_copy = QPushButton("Copy for your AI agent")
        btn_copy.setObjectName("IconSearchBtn")
        btn_copy.clicked.connect(self._copy_agent_brief)
        row.addWidget(btn_copy)
        inner.addLayout(row)

        lay.addLayout(inner)
        return card

    def _copy_agent_brief(self) -> None:
        QApplication.clipboard().setText(AGENT_BRIEF)
        self.lbl_copy_hint.setText("Copied \u2014 paste it to your assistant.")

    # ------------------------------------------------------------------
    # Actions & Event Handlers
    # ------------------------------------------------------------------

    def _switch_tab(self, index: int) -> None:
        self.stack.setCurrentIndex(index)
        for i, btn in enumerate(self._nav_buttons):
            btn.setProperty("active", i == index)
            btn.style().unpolish(btn)
            btn.style().polish(btn)

    def _toggle_strategy_fields(self) -> None:
        is_restr = self.rb_restriction.isChecked()
        self.restriction_box.setVisible(is_restr)
        self.overlap_box.setVisible(not is_restr)

    def _browse_gene(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Select Target Gene / mRNA Record",
            "",
            "Sequence files (*.gb *.gbk *.gbff *.fasta *.fa *.fna *.embl *.dna);;All files (*.*)",
        )
        if path:
            self.ed_accession.setText(path)
            if not self.ed_gene_symbol.text().strip():
                self.ed_gene_symbol.setText(Path(path).stem)

    def _browse_vector(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Select Vector Backbone",
            "",
            "Vector files (*.dna *.gb *.gbk *.gbff *.fasta *.fa *.embl);;All files (*.*)",
        )
        if path:
            self.ed_vector.setText(path)

    def _load_bte401_preset(self, quiet: bool = False) -> None:
        fix = _fixtures_dir()
        mrna = fix / "NM_024334.gb"
        vec = fix / "OL989372_pET28a_derivative.gb"
        self.ed_accession.setText(str(mrna) if mrna.exists() else "NM_024334")
        self.ed_gene_symbol.setText("TMEM43")
        self.ed_cds_span.setText("")
        self.ed_vector.setText(str(vec) if vec.exists() else "")
        self.rb_restriction.setChecked(True)
        self.ed_enzymes.setText("")
        self.chk_ntag.setChecked(True)
        self.chk_ctag.setChecked(True)
        self.chk_stop.setChecked(False)
        self.cmb_host.setCurrentText("Escherichia coli BL21(DE3)")
        if not quiet:
            self.lbl_status.setText("Loaded BTE401 TMEM43 example.")

    def _build_request(self) -> CloningRequest:
        acc = self.ed_accession.text().strip()
        gene_sym = self.ed_gene_symbol.text().strip() or (
            Path(acc).stem if acc else "")
        # A gene symbol and a species are enough: leaving the accession blank
        # has the designer resolve a curated RefSeq mRNA itself. Only when
        # both are missing is there nothing to work from.
        if not acc and not gene_sym:
            raise ValueError(
                "Enter a gene symbol (with the organism), or an NCBI "
                "accession, or choose a gene file.")
        gene_sym = gene_sym or "TargetGene"
        vec = self.ed_vector.text().strip()
        vec_name = Path(vec).stem if vec else "Vector"

        cds_span = None
        span_txt = self.ed_cds_span.text().strip()
        if span_txt:
            parts = span_txt.replace("-", "..").replace(":", "..").split("..")
            if len(parts) != 2:
                raise ValueError("CDS span must be formatted as start..end (e.g. 143..1345).")
            cds_span = (int(parts[0].strip()), int(parts[1].strip()))

        is_overlap = self.rb_overlap.isChecked()
        fwd_enz = rev_enz = ""
        if not is_overlap and self.ed_enzymes.text().strip():
            eparts = [p.strip() for p in self.ed_enzymes.text().replace("+", ",").split(",") if p.strip()]
            if len(eparts) == 2:
                fwd_enz, rev_enz = eparts
            else:
                raise ValueError("Enter two enzymes separated by a comma (e.g. NdeI, XhoI), or leave blank for auto-ranking.")

        safe_proj = "".join(c if c.isalnum() or c in "-_" else "_" for c in f"{gene_sym}_{vec_name}")
        return CloningRequest(
            project_name=safe_proj,
            gene_symbol=gene_sym,
            accession=acc,
            cds_span=cds_span,
            vector_name=vec_name,
            vector_file=vec,
            expression_host=self.cmb_host.currentText().strip() or "Escherichia coli BL21(DE3)",
            strategy="overlap" if is_overlap else "restriction",
            overlap_engine=self.cmb_overlap_engine.currentText(),
            homology_length=self.spn_homology.value(),
            want_n_terminal_tag=self.chk_ntag.isChecked(),
            want_c_terminal_tag=self.chk_ctag.isChecked(),
            keep_native_stop=self.chk_stop.isChecked(),
            forward_enzyme=fwd_enz,
            reverse_enzyme=rev_enz,
            leader_bases="auto",
            outdir=_default_outdir(),
        )

    def _load_config_dialog(self) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "Load request.json", "", "JSON (*.json)")
        if not path:
            return
        req = CloningRequest.from_json(Path(path))
        self.ed_accession.setText(req.accession)
        self.ed_gene_symbol.setText(req.gene_symbol)
        self.ed_cds_span.setText(f"{req.cds_span[0]}..{req.cds_span[1]}" if req.cds_span else "")
        self.ed_vector.setText(req.vector_file)
        if req.strategy == "overlap":
            self.rb_overlap.setChecked(True)
            self.cmb_overlap_engine.setCurrentText(req.overlap_engine)
            self.spn_homology.setValue(req.homology_length)
        else:
            self.rb_restriction.setChecked(True)
            self.ed_enzymes.setText(
                f"{req.forward_enzyme}, {req.reverse_enzyme}"
                if req.forward_enzyme and req.reverse_enzyme else ""
            )
        self.chk_ntag.setChecked(req.want_n_terminal_tag)
        self.chk_ctag.setChecked(req.want_c_terminal_tag)
        self.chk_stop.setChecked(req.keep_native_stop)
        self.cmb_host.setCurrentText(req.expression_host)
        self.lbl_status.setText(f"Loaded config: {Path(path).name}")

    def _save_config_dialog(self) -> None:
        try:
            req = self._build_request()
        except ValueError as exc:
            QMessageBox.warning(self, "Invalid Input", str(exc))
            return
        path, _ = QFileDialog.getSaveFileName(self, "Save request.json", "request.json", "JSON (*.json)")
        if path:
            req.to_json(Path(path))
            self.lbl_status.setText(f"Saved config: {Path(path).name}")

    def _run_design(self) -> None:
        try:
            req = self._build_request()
        except ValueError as exc:
            QMessageBox.warning(self, "Invalid Input", str(exc))
            return

        self.btn_run.setEnabled(False)
        self.lbl_status.setText("Starting cloning pipeline...")

        self._thread = QThread(self)
        self._worker = _PipelineWorker(req)
        self._worker.moveToThread(self._thread)
        self._thread.started.connect(self._worker.run)
        self._worker.progress.connect(self.lbl_status.setText)
        self._worker.finished.connect(self._on_run_finished)
        self._worker.failed.connect(self._on_run_failed)
        self._worker.finished.connect(self._thread.quit)
        self._worker.failed.connect(self._thread.quit)
        self._thread.start()

    def _on_run_finished(self, res: dict) -> None:
        self.btn_run.setEnabled(True)
        self._last_result = res
        self.btn_open_folder.setEnabled(True)
        self.btn_open_docx.setEnabled(True)
        self.lbl_status.setText(f"Done: {res.get('chosen_pair') or 'complete'}")
        self._populate_results(res)

    def _on_run_failed(self, tb: str) -> None:
        self.btn_run.setEnabled(True)
        self.lbl_status.setText("Run failed.")
        QMessageBox.critical(self, "Pipeline Error", tb)

    # ------------------------------------------------------------------
    # Result Population
    # ------------------------------------------------------------------

    def _set_pixmap(self, label: QLabel, path: Path | None, max_w: int, max_h: int) -> None:
        if path and Path(path).exists():
            pm = QPixmap(str(path))
            avail_w = max(label.width() - 12, 220)
            avail_h = max(label.height() - 12, 180)
            target_w = min(max_w, avail_w)
            target_h = min(max_h, avail_h) if label.height() > 1 else max_h
            label.setPixmap(
                pm.scaled(target_w, target_h, Qt.KeepAspectRatio, Qt.SmoothTransformation)
            )
            # The maps are the point of the app, and a thumbnail is not
            # readable: clicking one opens the full-resolution PNG.
            label.setCursor(Qt.PointingHandCursor)
            label.setToolTip("Click to open the full-size figure")
            label.mousePressEvent = lambda _e, p=Path(path): self._open_path(p)
        else:
            label.setText("Not available")
            label.setCursor(Qt.ArrowCursor)
            label.setToolTip("")

    def _populate_results(self, res: dict) -> None:
        figs = res.get("figures", {})
        ctx = res.get("context", {})
        tables = ctx.get("tables", {})

        self._set_pixmap(self.lbl_fig_before, figs.get("vector_before"), 460, 460)
        self._set_pixmap(self.lbl_fig_after, figs.get("vector_after"), 460, 460)
        self._set_pixmap(self.lbl_fig_enzymes, figs.get("enzyme_scores"), 1200, 420)
        self._set_pixmap(self.lbl_fig_primers, figs.get("primer_map"), 1200, 360)
        self._set_pixmap(self.lbl_fig_cassette, figs.get("cassette"), 1200, 420)

        pair_txt = res.get("chosen_pair") or "None"
        verdict = "ACCEPTED" if res.get("chosen_passed") else "REJECTED"
        self.lbl_sum_pair.setText(f"{pair_txt} [{verdict}]")
        clen = res.get("construct_len")
        self.lbl_sum_size.setText(f"{clen:,} bp" if clen else "—")

        expr_rows = tables.get("expression", [])
        cai_val = next((r["value"] for r in expr_rows if "CAI" in r.get("metric", "")), "—")
        expr_verdict = res.get("expression_verdict", "")
        cai_status = "PASS" if "favorable" in expr_verdict else ("FLAG" if "moderate" in expr_verdict else "FAIL")
        self.lbl_sum_cai.setText(cai_val)
        self.lbl_sum_cai.setStyleSheet(_make_pill(cai_val, cai_status).styleSheet())

        failed = res.get("failed_checks", [])
        rf_status = "FAIL" if failed else "PASS"
        self.lbl_sum_frame.setText(rf_status)
        self.lbl_sum_frame.setStyleSheet(_make_pill(rf_status, rf_status).styleSheet())

        # Validation grid (2 columns)
        while self.val_grid.count():
            item = self.val_grid.takeAt(0)
            if item.widget():
                item.widget().deleteLater()
        checks = tables.get("construct_checks", [])[:8]
        for idx, chk in enumerate(checks):
            row_w = QWidget()
            rlay = QHBoxLayout(row_w)
            rlay.setContentsMargins(0, 0, 0, 0)
            rlay.setSpacing(8)
            name_lbl = QLabel(chk.get("check", ""))
            name_lbl.setWordWrap(True)
            pill = _make_pill(chk.get("result", ""), chk.get("result", "PASS"))
            pill.setFixedWidth(58)
            rlay.addWidget(name_lbl, 1)
            rlay.addWidget(pill)
            self.val_grid.addWidget(row_w, idx // 2, idx % 2)

        _populate_table(self.tbl_enzymes, tables.get("enzyme_pairs", []))
        _populate_table(self.tbl_final_primers, tables.get("final_primers", []))
        _populate_table(self.tbl_primer_pairs, tables.get("primer_pairs", []))
        _populate_table(self.tbl_construct_checks, tables.get("construct_checks", []))
        _populate_table(self.tbl_expression, expr_rows)
        notes = ctx.get("text", {}).get("expression_notes", [])
        self.lbl_expr_notes.setText("Notes: " + " | ".join(notes) if notes else "No expression warnings.")

        _populate_table(self.tbl_provenance, tables.get("provenance", []))
        self.lbl_package_paths.setText(
            f"Report: {res.get('report')}\n"
            f"ZIP Package: {res.get('zip')}\n"
            f"Output Folder: {res.get('outdir')}"
        )

    def _open_path(self, path: Path) -> None:
        if not path.exists():
            return
        if sys.platform.startswith("win"):
            os.startfile(str(path))  # noqa: S606
        elif sys.platform == "darwin":
            subprocess.Popen(["open", str(path)])  # noqa: S603, S607
        else:
            subprocess.Popen(["xdg-open", str(path)])  # noqa: S603, S607

    def _open_output_folder(self) -> None:
        if self._last_result:
            self._open_path(Path(self._last_result["outdir"]))

    def _open_docx_report(self) -> None:
        if self._last_result:
            self._open_path(Path(self._last_result["report"]))


def main(argv: list[str] | None = None) -> int:
    import argparse

    ap = argparse.ArgumentParser(add_help=True)
    ap.add_argument("--smoke-test", metavar="OUTDIR", default=None,
                    help="Run automated end-to-end verification in the GUI and exit.")
    args, qt_args = ap.parse_known_args(argv)

    app = QApplication.instance() or QApplication([sys.argv[0], *qt_args])
    win = CloningDesignerWindow()
    if args.smoke_test:
        out_root = Path(args.smoke_test)
        out_root.mkdir(parents=True, exist_ok=True)
        win.show()
        app.processEvents()

        # 1. Restriction mode end-to-end
        win._load_bte401_preset(quiet=True)
        req_r = win._build_request()
        req_r.outdir = str(out_root)
        res_r = pipeline.run(req_r, progress=lambda *a, **k: None)
        res_r["context"] = json.loads(
            (Path(res_r["outdir"]) / "analysis" / "run_context.json").read_text(encoding="utf-8"))
        win._on_run_finished(res_r)
        app.processEvents()
        assert res_r["chosen_passed"], "Restriction preset failed"
        assert Path(res_r["report"]).exists(), "Missing DOCX report"
        assert Path(res_r["zip"]).exists(), "Missing ZIP package"
        assert "NdeI + XhoI" in win.lbl_sum_pair.text()
        assert win.tbl_enzymes.rowCount() > 0
        assert win.tbl_expression.rowCount() > 0

        # 2. Overlap mode end-to-end
        win.rb_overlap.setChecked(True)
        req_o = win._build_request()
        req_o.project_name = "SMOKE_OVERLAP"
        req_o.insertion_point = 5130
        req_o.resume_at = 6673
        req_o.outdir = str(out_root)
        res_o = pipeline.run(req_o, progress=lambda *a, **k: None)
        res_o["context"] = json.loads(
            (Path(res_o["outdir"]) / "analysis" / "run_context.json").read_text(encoding="utf-8"))
        win._on_run_finished(res_o)
        app.processEvents()
        assert res_o["chosen_passed"], "Overlap mode failed"
        assert Path(res_o["report"]).exists(), "Missing overlap DOCX"
        assert Path(res_o["zip"]).exists(), "Missing overlap ZIP"

        print("SMOKE_TEST_OK", res_r["chosen_pair"], res_r["construct_len"],
              res_o["chosen_pair"], res_o["construct_len"])
        win.close()
        return 0

    win.show()
    return app.exec()


if __name__ == "__main__":
    raise SystemExit(main())
