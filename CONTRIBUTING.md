# Contributing to Computational Cloning Designer

Thank you for your interest in contributing! This project is open-source under the [MIT License](LICENSE) — you are welcome to fork, study, adapt, and contribute improvements back.

## Development Setup

```powershell
git clone https://github.com/Tafsirul22/Computational-Cloning-Designer.git
cd Computational-Cloning-Designer
pip install -e ".[test,packaging]"
```

## Running Tests

Every pull request must pass the full test suite (with warnings treated as errors) and the scientific marker harness:

```powershell
python -m pytest
python tests/marker/check_bte401_marker.py --mrna tests/marker/fixtures/NM_024334.gb --vector tests/marker/fixtures/OL989372_pET28a_derivative.gb
```

Note that `check_bte401_marker.py` is a dual fixture and is expected to report `PASS 20, FAIL 1, BLOCK 0, FLAG 2`.

## Pull Request Guidelines
- Keep changes focused and include unit or integration tests for new behavior.
- Preserve existing provenance, checksums, and computational-only disclaimers in reports.
- Do not commit generated `output/`, `build/`, `dist/`, or `release/` artifacts.
