"""The agent brief shown in the app and shipped beside the executable.

Kept as a Python string rather than a data file so the frozen application
cannot lose it: PyInstaller bundles the module, and `packaging/build_distro.py`
writes the same text into the portable folder.
"""

from __future__ import annotations

from ccd import __version__

AGENT_BRIEF = f"""\
# Working with Computational Cloning Designer v{__version__}

You are helping someone use a desktop application that designs a molecular
cloning strategy: it places the coding sequence of a gene into a plasmid
vector and produces the primers, the enzyme choice, the predicted construct
and a written report. Use this brief to prepare their inputs, to read the
output, and to catch the mistakes the tool cannot catch for them.

## What the application does

Given an insert gene record and a vector backbone, it:

1. Reads the insert CDS and the vector, and records the checksum and source
   of both (provenance is written into every report).
2. Screens restriction enzymes, applying hard filters first, then ranking
   what survives by a weighted score. A pair that fails a hard filter is
   never recommended, whatever its score.
3. Designs PCR primers whose 5' tails add the chosen restriction sites (plus
   leader bases, so the enzyme can cut near the end of the amplicon).
4. Assembles the predicted recombinant plasmid and checks it: insert
   identity and orientation, construct length arithmetic, open reading
   frame, both junction sequences, and any affinity tags.
5. Estimates expression in the chosen host (codon adaptation, rare codons).
6. Writes figures, CSV tables, a DOCX report and a ZIP package.

## The inputs it needs

| Input | Notes |
|---|---|
| Target gene (insert) | An NCBI accession, or a local FASTA / GB / GBK / EMBL file. |
| CDS span | Optional. Leave blank to use the record's own annotation. |
| Vector backbone | A GenBank file. **Features matter** — see the pitfalls. |
| Cloning strategy | `restriction` (cut and ligate) or `overlap` (Gibson / In-Fusion / LIC). |
| Enzymes | Optional. Leave blank to let it choose; name a pair to force one. |
| Tags, stop codon | Whether to keep the vector's N- and C-terminal tags in frame, and whether to keep the insert's own stop codon. |
| Expression host | Drives the codon-usage check only. |

## Reading the output

* **Enzyme table.** `accepted` means every hard filter passed. `REJECTED`
  rows carry the reason in plain words — read the reason before suggesting
  the pair be used anyway.
* **Construct checks.** Every row should read PASS. The two junction rows
  show the actual sequence either side of the join, with `|` marking the
  boundary; check the reading frame yourself if anything downstream is
  tagged.
* **Figures.** The before and after plasmid maps, the enzyme ranking, the
  primer placement and the expression cassette. Clicking a figure in the
  app opens it full size.
* **`analysis/run_context.json`.** Every number the report quotes, in
  machine-readable form. Read this rather than parsing the DOCX.

## Pitfalls to check for them

1. **Use cDNA, not genomic DNA, as the PCR template** for any
   intron-containing gene. The tool designs against the CDS; amplifying
   genomic DNA would carry the introns.
2. **An unannotated insert in the vector.** If the vector GenBank has no
   feature for the sequence being replaced — common in depositor-submitted
   Addgene files — the tool cannot locate it and will fall back to its
   default insertion point, leaving the old insert in place and reporting a
   construct that is too long. Confirm the vector's features cover whatever
   is meant to be removed, or state the insertion point explicitly.
3. **Enzymes must be absent from the insert.** If no clean pair exists, that
   is a property of the sequences, not a gap in the enzyme list; adding more
   enzymes will not help. The usual fix is to add the sites on the primer
   tails, which is what this tool does.
4. **Check what the digest removes.** Cutting at a site upstream of the
   insert can also delete vector elements between that site and the insert —
   a ribosome binding site, for example. The designer handles this: it
   rebuilds that context verbatim on the primer tail, and says so in a
   `vector context rebuilt on the primer tails` row giving the span added to
   each primer. Check that row against the parent vector before ordering,
   because it is the one part of the primer that is not simply a site. Turn
   it off with `restore_removed_features=False` to see which pairs survive
   without it; `max_restore_nt` caps how long a tail may get.
5. **Dam/Dcm methylation.** A site overlapping `GATC` may be blocked in DNA
   from a standard *E. coli* strain.
6. **The report is a design, not a result.** Nothing here has been done at
   the bench; it predicts what should happen.

## How to be useful

Prepare the inputs, then read the output critically: name the pitfall that
applies, quote the row or junction you are relying on, and say plainly when
a design cannot work rather than finding a way to call it acceptable.
"""
