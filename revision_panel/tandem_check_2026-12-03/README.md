# Tandem check of low-level CLsat families, 2026-12-03

HiFi read windows of 450 bp (the 150-bp CLsat3 piece plus 150 bp each side), aligned with
`mafft --adjustdirection --keeplength --addfragments` to three CLsat3 units (first 438 bp of the CLsat3 ladder entry).
Source: KIT:/data/V/toki/clsat_map/tandem_check_2026-12-03/ (readfirst hits.tsv of mix80 and uni224; script k7.sh/k8.sh).

- `mixta80_CLsat3_pieces_450bp_vs_CLsat3x3.fa`: all 67 CLsat3 pieces in D. mixta HiFi (row names: set|lone or runN|read|offset).
- `unisexualis224_CLsat3_tandem_30_450bp_vs_CLsat3x3.fa`: 30 pieces from CLsat3 runs of >=5 pieces in D. unisexualis (tandem side).
- `mixta80_control_4kb_away_450bp_vs_CLsat3x3.fa`: control, windows 4 kb from the mixta hits in the same reads.
