# Four L. agilis-like CLsat copies outside the arrays, aligned with the candidates (2026-12-03)

`agilis_like_copies_vs_candidates.aln.fa` (MAFFT L-INS-i, 39 rows, 158 columns). Every row starts at position 1 of the
CLsat3.2 consensus (frame AAAGAAG):

- CLsat3.2 and CLsat3.1 consensuses (`solos/subsubfamily_consensuses_AAAGAAG.fasta`);
- the 23 full monomers of the two L. agilis 147-bp arrays (NC_046330.1:466006-467827 and 479892-481857, chromosome W,
  GCF_009819535.1), re-cut at CLsat3.2 position 1 from `outgroup_agilis/NC_046330_464006_483857.fa` (`build_in.py`);
- the monomers of the four stage-22 copies Smix00002, Smix00015, Smix00021 (D. mixta) and Sarmm00006 (armm), from the
  stacked views `solos/stacked/` (one-off IDs Smix00073, Smix00225, Smix00253, Sarmm00039), upper case; flank units in
  lower case, kept only when they are units of the repeat (>= 65% to an L. agilis unit or CLsat3.2; all kept ones 81-82%,
  all dropped ones without a 100-column match; `keep.py`).

Smix00015, Smix00021 and Sarmm00006 are one sequence: over 837 bp including three flank units on each side, Smix00015
and Smix00021 differ at 2 positions and Sarmm00006 equals Smix00021. Smix00002 is a different sequence.

Identities (`agilis23.py` / `agilis23.out`; local alignment against the other sequence written twice, better strand,
>= 100 aligned columns): copy monomers to the nearest of the 23 L. agilis monomers 82-86%, to CLsat3.2 64-73%.
