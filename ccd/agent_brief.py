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
| Target gene (insert) | A gene symbol with the organism is enough -- leave the accession blank and a curated RefSeq mRNA is fetched. An NCBI accession or a local FASTA / GB / GBK / EMBL file also works; a FASTA carries no CDS annotation, so if its header names an accession the annotation is fetched and used, provided the sequence is identical. The transcript is deliberately mRNA, not genomic DNA: *E. coli* cannot splice out introns. |
| CDS span | Optional. Leave blank to use the record's own annotation. |
| Vector backbone | A GenBank file. **Features matter** — see the pitfalls. |
| Cloning strategy | `restriction` (cut and ligate) or `overlap` (Gibson / In-Fusion / LIC). |
| Enzymes | Optional. Leave blank to let it choose; name a pair to force one. |
| Tags, stop codon | Whether to keep the vector's N- and C-terminal tags in frame, and whether to keep the insert's own stop codon. |
| Expression host | Drives the codon-usage check only. |

## The prompt it writes for you

Every run writes `report/agent_prompt.txt`, repeated as section 9 of the
.docx. It is a prompt describing that run specifically: the record it
resolved, the route and enzymes, the primer sequences in full, which checks
failed, and the name of every file the run produced. Paste it in with those
files rather than describing the run yourself. It names the failures on
purpose -- an agent told a design is validated will write that it is.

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
3. **A conventional pair must be absent from the insert.** If no clean pair
   exists, that is a property of the sequences, not a gap in the enzyme list;
   adding more enzymes will not help, and neither will asking for a longer
   list. The sites go on the primer tails instead, which is what this tool
   does -- and when even that cannot work because the insert carries the site
   already, see pitfall 5.
4. **Check what the digest removes.** Cutting at a site upstream of the
   insert can also delete vector elements between that site and the insert —
   a ribosome binding site, for example. The designer handles this: it
   rebuilds that context verbatim on the primer tail, and says so in a
   `vector context rebuilt on the primer tails` row giving the span added to
   each primer. Check that row against the parent vector before ordering,
   because it is the one part of the primer that is not simply a site. Turn
   it off with `restore_removed_features=False` to see which pairs survive
   without it; `max_restore_nt` caps how long a tail may get.
5. **A long insert will not have a clean pair, and that is normal.** A
   6-cutter is absent from a 4 kb CDS only by luck -- 163 of 250 orderable
   enzymes cut inside the 4,443 bp CFTR CDS -- so requiring a site absent
   from the insert fails as genes get longer. When no conventional pair
   survives, the run escalates by itself: it opens the vector with ordinary
   enzymes as before, but builds the insert's overhangs by PCR with Type IIS
   tails, which cut outside their own recognition sequence. Look for the
   `route: Type IIS tails (<enzyme>)` row. The two digests are separate, so
   sites for that enzyme *in the vector* do not matter; only the amplicon has
   to be clean. Both junctions are scarless. Turn it off with
   `allow_type_iis=False`, or pin the enzyme with `type_iis_shortlist`.
   Naming `forward_enzyme`/`reverse_enzyme` disables the escalation, so the
   run tells you why your pair fails instead of silently changing route.
6. **The enzyme named may not be the one you know.** Isoschizomers cut
   identically, so one per cut signature is reported, preferring what the
   supplier actually stocks. The report lists the interchangeable names --
   `FspI (also Acc16I, NsbI)` -- and any of them will do.
7. **Dam/Dcm methylation is checked per site, not per enzyme.** XbaI's own
   site carries no `GATC`, but `TCTAGATC` does, so whether it cuts depends on
   the bases around it. The run reports `Dam/Dcm methylation of the vector
   sites`; a FLAG there means you need the plasmid from a dam-/dcm- strain
   such as JM110. Only the vector is checked -- the insert arrives as a PCR
   product, and polymerases do not methylate.
8. **Domestication changes the DNA you order.** When no Type IIS enzyme is
   clean on the insert either, the run removes the offending site by swapping
   codons for synonymous ones; look for `route: type_iis_domesticated` and
   the FLAG naming the enzyme and every codon changed. The protein is
   identical, and the run verifies that by translating both sequences. The
   DNA is no longer wild-type cDNA, though: if a change sits more than ~45 nt
   from an end, no primer can introduce it, so the insert must be ordered as
   a synthetic gene or built by overlap-extension PCR. The report says which.
   Check the changed codons before ordering, or pass
   `allow_domestication=False` to be told no design exists instead.
9. **The designer may propose a vector that does not exist.** When no
   backbone can take the insert even after domestication, the run builds one
   around it from parts harvested out of the vector you supplied -- origin,
   marker, promoter, RBS, terminator -- and reports `route: de_novo_vector`
   with a FLAG saying `vector proposed, not obtained`. Every part is a real
   sequence from a real plasmid, but the arrangement has never been tested
   and the backbone has to be synthesised or assembled before anything can
   be cloned into it. It carries no affinity tag, so the tag checks fail by
   design. Treat it as a starting point to verify by sequencing, not as a
   plasmid you can order. `allow_denovo_vector=False` forbids it.
10. **Screen the colonies before sequencing.** The run names enzymes whose
   band pattern separates a correct clone from religated parent, counting
   only bands a 1% gel resolves.
11. **The report is a design, not a result.** Nothing here has been done at
   the bench; it predicts what should happen.

## How to be useful

Prepare the inputs, then read the output critically: name the pitfall that
applies, quote the row or junction you are relying on, and say plainly when
a design cannot work rather than finding a way to call it acceptable.
"""
