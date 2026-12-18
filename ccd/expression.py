"""Host expression feasibility and codon-usage analysis (AUDIT.md G-23).

Computes sequence-derived indicators for heterologous expression in the
declared host: Codon Adaptation Index (CAI), rare-codon fraction and clusters,
overall and 3rd-position GC content, sliding-window GC extremes, internal
Shine-Dalgarno motifs (for prokaryotic hosts), and homopolymer runs.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, asdict

# Relative adaptiveness w_ij (fraction of max synonymous codon frequency in
# highly expressed genes; 1.0 = optimal codon for that amino acid).
# Sources: Sharp & Li (1987) / Kazusa Codon Usage Database.
_ECOLI_W: dict[str, float] = {
    "TTT": 0.296, "TTC": 1.000, "TTA": 0.020, "TTG": 0.020,
    "CTT": 0.042, "CTC": 0.037, "CTA": 0.007, "CTG": 1.000,
    "ATT": 0.185, "ATC": 1.000, "ATA": 0.003, "ATG": 1.000,
    "GTT": 1.000, "GTC": 0.066, "GTA": 0.495, "GTG": 0.221,
    "TCT": 1.000, "TCC": 0.744, "TCA": 0.077, "TCG": 0.017,
    "CCT": 0.070, "CCC": 0.012, "CCA": 0.135, "CCG": 1.000,
    "ACT": 0.965, "ACC": 1.000, "ACA": 0.076, "ACG": 0.099,
    "GCT": 1.000, "GCC": 0.122, "GCA": 0.586, "GCG": 0.424,
    "TAT": 0.239, "TAC": 1.000, "CAT": 0.291, "CAC": 1.000,
    "CAA": 0.124, "CAG": 1.000, "AAT": 0.051, "AAC": 1.000,
    "AAA": 1.000, "AAG": 0.253, "GAT": 0.434, "GAC": 1.000,
    "GAA": 1.000, "GAG": 0.259, "TGT": 0.500, "TGC": 1.000,
    "TGG": 1.000, "CGT": 1.000, "CGC": 0.356, "CGA": 0.004,
    "CGG": 0.004, "AGT": 0.085, "AGC": 0.410, "AGA": 0.004,
    "AGG": 0.002, "GGT": 1.000, "GGC": 0.724, "GGA": 0.010,
    "GGG": 0.019,
}

_YEAST_W: dict[str, float] = {
    "TTT": 0.113, "TTC": 1.000, "TTA": 0.117, "TTG": 1.000,
    "CTT": 0.006, "CTC": 0.002, "CTA": 0.039, "CTG": 0.003,
    "ATT": 0.823, "ATC": 1.000, "ATA": 0.005, "ATG": 1.000,
    "GTT": 1.000, "GTC": 0.831, "GTA": 0.002, "GTG": 0.018,
    "TCT": 1.000, "TCC": 0.693, "TCA": 0.036, "TCG": 0.005,
    "CCT": 0.047, "CCC": 0.009, "CCA": 1.000, "CCG": 0.002,
    "ACT": 0.875, "ACC": 1.000, "ACA": 0.012, "ACG": 0.006,
    "GCT": 1.000, "GCC": 0.316, "GCA": 0.015, "GCG": 0.001,
    "TAT": 0.071, "TAC": 1.000, "CAT": 0.245, "CAC": 1.000,
    "CAA": 1.000, "CAG": 0.015, "AAT": 0.053, "AAC": 1.000,
    "AAA": 0.135, "AAG": 1.000, "GAT": 0.554, "GAC": 1.000,
    "GAA": 1.000, "GAG": 0.016, "TGT": 1.000, "TGC": 0.077,
    "TGG": 1.000, "CGT": 0.137, "CGC": 0.002, "CGA": 0.002,
    "CGG": 0.002, "AGT": 0.021, "AGC": 0.054, "AGA": 1.000,
    "AGG": 0.003, "GGT": 1.000, "GGC": 0.019, "GGA": 0.002,
    "GGG": 0.004,
}

_HUMAN_W: dict[str, float] = {
    "TTT": 0.840, "TTC": 1.000, "TTA": 0.194, "TTG": 0.326,
    "CTT": 0.333, "CTC": 0.495, "CTA": 0.181, "CTG": 1.000,
    "ATT": 0.770, "ATC": 1.000, "ATA": 0.359, "ATG": 1.000,
    "GTT": 0.391, "GTC": 0.517, "GTA": 0.252, "GTG": 1.000,
    "TCT": 0.776, "TCC": 0.903, "TCA": 0.625, "TCG": 0.228,
    "CCT": 0.888, "CCC": 1.000, "CCA": 0.858, "CCG": 0.349,
    "ACT": 0.695, "ACC": 1.000, "ACA": 0.799, "ACG": 0.322,
    "GCT": 0.674, "GCC": 1.000, "GCA": 0.573, "GCG": 0.268,
    "TAT": 0.792, "TAC": 1.000, "CAT": 0.719, "CAC": 1.000,
    "CAA": 0.360, "CAG": 1.000, "AAT": 0.887, "AAC": 1.000,
    "AAA": 0.764, "AAG": 1.000, "GAT": 0.869, "GAC": 1.000,
    "GAA": 0.728, "GAG": 1.000, "TGT": 0.840, "TGC": 1.000,
    "TGG": 1.000, "CGT": 0.382, "CGC": 0.870, "CGA": 0.521,
    "CGG": 0.958, "AGT": 0.621, "AGC": 1.000, "AGA": 1.000,
    "AGG": 0.992, "GGT": 0.478, "GGC": 1.000, "GGA": 0.735,
    "GGG": 0.735,
}

_HOST_TABLES: list[tuple[tuple[str, ...], str, dict[str, float], bool]] = [
    (("escherichia", "e. coli", "ecoli", "bl21", "dh5"), "Escherichia coli", _ECOLI_W, True),
    (("saccharomyces", "yeast", "pichia"), "Saccharomyces cerevisiae", _YEAST_W, False),
    (("homo", "human", "hek", "cho", "mammalian"), "Homo sapiens", _HUMAN_W, False),
]


def _resolve_host(host_name: str) -> tuple[str, dict[str, float], bool, bool]:
    low = host_name.lower()
    for keys, label, table, is_prok in _HOST_TABLES:
        if any(k in low for k in keys):
            return label, table, is_prok, False
    return f"Escherichia coli (fallback for '{host_name}')", _ECOLI_W, True, True


@dataclass
class ExpressionReport:
    host_matched: str
    cai: float
    total_codons: int
    rare_codon_count: int
    rare_codon_pct: float
    rare_codon_clusters: int
    gc_pct: float
    gc3_pct: float
    gc_extreme_windows: int
    internal_sd_sites: int
    homopolymer_runs: int
    verdict: str
    notes: list[str]

    def rows(self) -> list[dict]:
        return [
            {"metric": "Expression host model", "value": self.host_matched},
            {"metric": "Codon Adaptation Index (CAI)", "value": f"{self.cai:.3f}"},
            {"metric": "Sense codons analysed", "value": str(self.total_codons)},
            {"metric": "Rare codons (w < 0.10)",
             "value": f"{self.rare_codon_count} ({self.rare_codon_pct:.1f}%)"},
            {"metric": "Rare-codon clusters (>=2 adjacent)",
             "value": str(self.rare_codon_clusters)},
            {"metric": "Overall GC / GC3",
             "value": f"{self.gc_pct:.1f}% / {self.gc3_pct:.1f}%"},
            {"metric": "Extreme 50 bp GC windows (<25% or >75%)",
             "value": str(self.gc_extreme_windows)},
            {"metric": "Internal Shine-Dalgarno motifs",
             "value": str(self.internal_sd_sites)},
            {"metric": "Homopolymer runs (>=6 nt)",
             "value": str(self.homopolymer_runs)},
            {"metric": "Feasibility assessment", "value": self.verdict},
        ]

    def as_dict(self) -> dict:
        return asdict(self)


def analyze_expression(cds: str, expression_host: str) -> ExpressionReport:
    """Compute host codon-usage & sequence-complexity metrics for `cds`."""
    seq = cds.upper()
    host_label, table, is_prok, is_fallback = _resolve_host(expression_host)
    codons = [seq[i:i + 3] for i in range(0, len(seq) - 2, 3)]
    # Exclude terminal stop codon
    if codons and codons[-1] in ("TAA", "TAG", "TGA"):
        codons = codons[:-1]

    weights: list[float] = []
    rare_flags: list[bool] = []
    gc3_hits = 0
    for c in codons:
        w = table.get(c)
        if w is not None:
            weights.append(max(w, 1e-4))
            rare_flags.append(w < 0.10)
        else:
            rare_flags.append(False)
        if len(c) == 3 and c[2] in "GC":
            gc3_hits += 1

    cai = (math.exp(sum(math.log(w) for w in weights) / len(weights))
           if weights else 0.0)
    rare_cnt = sum(rare_flags)
    rare_pct = (100.0 * rare_cnt / len(codons)) if codons else 0.0

    # Count distinct runs of >=2 adjacent rare codons
    clusters = 0
    run = 0
    for flag in rare_flags:
        if flag:
            run += 1
            if run == 2:
                clusters += 1
        else:
            run = 0

    gc_pct = 100.0 * (seq.count("G") + seq.count("C")) / len(seq) if seq else 0.0
    gc3_pct = (100.0 * gc3_hits / len(codons)) if codons else 0.0

    win = 50
    extreme_wins = 0
    if len(seq) >= win:
        for i in range(0, len(seq) - win + 1, 10):
            sub = seq[i:i + win]
            wgc = 100.0 * (sub.count("G") + sub.count("C")) / win
            if wgc < 25.0 or wgc > 75.0:
                extreme_wins += 1

    sd_sites = sum(seq.count(m) for m in ("AGGAGG", "AAGGAG")) if is_prok else 0
    homopoly = sum(seq.count(b * 6) for b in "ACGT")

    notes: list[str] = []
    if is_fallback:
        notes.append(f"Host '{expression_host}' not in codon table; used E. coli reference.")
    if cai < 0.55:
        notes.append(f"Low CAI ({cai:.2f} < 0.55) for {host_label}; codon optimization recommended.")
    if rare_pct > 10.0:
        notes.append(
            f"{rare_pct:.1f}% rare codons (w < 0.10); consider codon optimization"
            + (" or a rare-tRNA strain such as Rosetta(DE3)." if is_prok else "."))
    if clusters > 0:
        notes.append(f"{clusters} rare-codon cluster(s) (>=2 adjacent) may cause translational stalling.")
    if sd_sites > 0 and is_prok:
        notes.append(f"{sd_sites} internal Shine-Dalgarno motif(s) may trigger internal initiation.")
    if extreme_wins > 0:
        notes.append(f"{extreme_wins} 50 bp window(s) with extreme GC (<25% or >75%).")
    if homopoly > 0:
        notes.append(f"{homopoly} homopolymer run(s) (>=6 nt) may increase polymerase slippage.")

    if cai < 0.50 or rare_pct > 15.0 or clusters >= 5:
        verdict = "challenging — codon optimization recommended"
    elif notes:
        verdict = "moderate — review notes"
    else:
        verdict = "favorable"

    return ExpressionReport(
        host_matched=host_label,
        cai=round(cai, 3),
        total_codons=len(codons),
        rare_codon_count=rare_cnt,
        rare_codon_pct=round(rare_pct, 1),
        rare_codon_clusters=clusters,
        gc_pct=round(gc_pct, 1),
        gc3_pct=round(gc3_pct, 1),
        gc_extreme_windows=extreme_wins,
        internal_sd_sites=sd_sites,
        homopolymer_runs=homopoly,
        verdict=verdict,
        notes=notes,
    )
