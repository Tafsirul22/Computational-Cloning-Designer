# -*- mode: python ; coding: utf-8 -*-
import glob
import os
import primer3
from PyInstaller.utils.hooks import collect_data_files, collect_submodules

block_cipher = None

p3_dir = os.path.dirname(primer3.__file__)
p3_binaries = [(pyd, "primer3") for pyd in glob.glob(os.path.join(p3_dir, "*.pyd"))]
p3_datas = [(py, "primer3") for py in glob.glob(os.path.join(p3_dir, "*.py"))]
p3_src_dir = os.path.join(p3_dir, "src")
if os.path.exists(p3_src_dir):
    p3_datas.append((p3_src_dir, "primer3/src"))

datas = (
    collect_data_files("Bio")
    + collect_data_files("docx")
    + [
        ("../ccd/gui/assets", "ccd/gui/assets"),
        ("../tests/marker/fixtures", "tests/marker/fixtures"),
    ]
    + p3_datas
)

hiddenimports = (
    collect_submodules("ccd")
    + collect_submodules("engines")
    + collect_submodules("matplotlib.backends")
    + [
        "primer3",
        "primer3.bindings",
        "primer3.argdefaults",
        "primer3.p3helpers",
        "primer3.thermoanalysis",
    ]
)

a = Analysis(
    ["../ccd/gui/app.py"],
    pathex=[".."],
    binaries=p3_binaries,
    datas=datas,
    hiddenimports=hiddenimports,
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=[
        "PyQt5",
        "PyQt6",
        "tkinter",
        "torch",
        "torchvision",
        "torchaudio",
        "cupy",
        "numba",
        "pytest",
        "IPython",
    ],
    win_no_prefer_redirects=False,
    win_private_assemblies=False,
    cipher=block_cipher,
    noarchive=False,
)

pyz = PYZ(a.pure, a.zipped_data, cipher=block_cipher)

exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name="CloningDesigner",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=True,
    console=False,
    disable_windowed_traceback=False,
    argv_emulation=False,
    target_arch=None,
    codesign_identity=None,
    entitlements_file=None,
    icon="../ccd/gui/assets/icon.ico",
)

coll = COLLECT(
    exe,
    a.binaries,
    a.zipfiles,
    a.datas,
    strip=False,
    upx=True,
    upx_exclude=[],
    name="CloningDesigner",
)
