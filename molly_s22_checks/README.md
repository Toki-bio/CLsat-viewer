# Amazon molly, stage 22: checks shown as alignments

Revision check Q3 (2026-12-05). Positions P308 and P874 of the molly stage-22 run
(monsoon:/scratch/sk4386/molly_final/run_loci_s22/outside/positions.tsv) each hold two neighbouring mex satellite loci
(Smex00301 + Smex00302, 50 bp apart; Smex01822 + Smex01823, 47 bp apart). The read check found Smex00301 and Smex01822
absent from some assemblies, while the position lists those assemblies as present.

Each alignment is the same genomic region cut from every assembly (trace windows +-200 bp, oriented to the mex strand;
`_rc` = reverse complement), aligned with `mafft --localpair --maxiterate 1000 --thread 1`. Script: `q3_regions.sh`
(run on Monsoon in /scratch/sk4386/molly_final/s22/q3/).

BED (chrom = row name, ungapped row coordinates, 0-based half-open):
- orange: satellite loci from copies.tsv (id, family, length, identity to the family consensus);
- blue: the place between the two flank anchors found by the trace (outside/trace/status.tsv) for the tested satellite
  locus, with its length and status.

In a tandem array, the place of a gap inside the array is not determined by the aligner; read the gap as a length
difference of the array, not as a statement about which monomers are missing.

## MG18_units.aln.fa (2026-12-05)

Units of 15 MG18 satellite loci (12 with Tandem Repeats Finder period 41 = `L_`, 3 with period 123 = `H_`), cut in the
consensus frame by `mg18_units.py` (satpipe tests/stage22/molly_mg18_units.py: cyclic gap-aware alignment through the three
41-bp thirds of the MG18 consensus), full 41-column units only, written by molly_mg18_units_fasta.py, aligned with
`mafft --localpair --maxiterate 1000 --thread 1`. First three rows = consensus thirds R0, R1, R2. Row name =
`<L|H>_<satellite locus>_<assembly>_u<unit number>_R<third the unit was aligned to>`. Columns holding 1-2 bases are
single-unit insertions.
