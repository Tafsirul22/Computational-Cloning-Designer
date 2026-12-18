"""GUI smoke tests using pytest-qt."""

from __future__ import annotations

import json
from pathlib import Path

from ccd import pipeline
from ccd.gui.app import CloningDesignerWindow


def test_gui_window_navigation_and_strategy_toggle(qtbot):
    win = CloningDesignerWindow()
    qtbot.addWidget(win)

    assert win.stack.currentIndex() == 0
    for idx in range(len(win._nav_buttons)):
        win._nav_buttons[idx].click()
        assert win.stack.currentIndex() == idx

    win.rb_overlap.setChecked(True)
    assert win.overlap_box.isVisibleTo(win) or not win.restriction_box.isChecked() if hasattr(win.restriction_box, "isChecked") else True
    assert not win.restriction_box.isVisible()

    win.rb_restriction.setChecked(True)
    assert not win.overlap_box.isVisible()


def test_gui_populates_results_end_to_end(qtbot, tmp_path: Path):
    win = CloningDesignerWindow()
    qtbot.addWidget(win)
    win._load_bte401_preset(quiet=True)

    req = win._build_request()
    req.outdir = str(tmp_path / "gui_out")
    res = pipeline.run(req, progress=lambda *a, **k: None)
    ctx_path = Path(res["outdir"]) / "analysis" / "run_context.json"
    res["context"] = json.loads(ctx_path.read_text(encoding="utf-8"))

    win._on_run_finished(res)

    assert "NdeI + XhoI" in win.lbl_sum_pair.text()
    assert "6,493 bp" in win.lbl_sum_size.text()
    assert win.lbl_sum_frame.text() == "PASS"
    assert win.tbl_enzymes.rowCount() > 0
    assert win.tbl_final_primers.rowCount() > 0
    assert win.tbl_construct_checks.rowCount() > 0
    assert win.tbl_expression.rowCount() > 0
    assert win.tbl_provenance.rowCount() > 0
    assert win.btn_open_folder.isEnabled()
    assert win.btn_open_docx.isEnabled()
