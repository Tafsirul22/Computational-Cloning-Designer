# Security & Binary Release Hardening Policy

## Official Distribution Channels
Always download releases or clone source from the official repository:
- **GitHub:** `https://github.com/Tafsirul22/Computational-Cloning-Designer`

Verify downloaded release archives against the published `SHA256SUMS.txt` before running `CloningDesigner.exe`.

## Counter-REA Release Hardening (Optional)
Release builds can optionally be hardened against automated AI reverse-engineering agents using [BLA (`bla-agents`)](https://github.com/qybaihe/bla):

```powershell
python packaging/build_distro.py --harden
```

## Reporting Vulnerabilities
If you discover a security issue (e.g., unsafe file parsing, path traversal in package extraction, or dependency vulnerability), please open a private security advisory on GitHub rather than a public issue.
