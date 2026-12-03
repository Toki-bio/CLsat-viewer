# Recheck of the manuscript numbers with ALL 23 full L. agilis monomers (both arrays), same identity measure as agilis_check.py.
import re, glob
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Align import PairwiseAligner
loc = PairwiseAligner(mode='local', match_score=2, mismatch_score=-2, open_gap_score=-16, extend_gap_score=-3)
def ident(a, b):
    best = None
    for bb in (b + b, str(Seq(b).reverse_complement()) * 2):
        x = loc.align(a, bb)[0]; cols = [(p, q) for p, q in zip(x[0], x[1]) if p != '-' and q != '-']
        r = (100 * sum(p == q for p, q in cols) / max(1, len(cols)), len(cols), x.score)
        if best is None or r[2] > best[2]: best = r
    return best[0] if best[1] >= 100 else float('nan')
V = 'C:/work/CLsat-viewer'
cons = {r.id: str(r.seq).upper().replace('-', '') for r in SeqIO.parse(f'{V}/solos/subsubfamily_consensuses_AAAGAAG.fasta', 'fasta')}
ag = {r.id: str(r.seq).upper().replace('-', '') for r in SeqIO.parse(f'{V}/outgroup_agilis/Lagilis_147bp_arrays_monomers.aln.fa', 'fasta')
      if re.search(r'_m\d+$', r.id)}
ag = {k: v for k, v in ag.items() if len(v) >= 120}
print('L. agilis monomers used', len(ag))
six = [k for k in ag if k.startswith('NC_046330.1:466006') and int(k[-2:]) <= 6]
for old, new in (('Smix00073', 'Smix00002'), ('Smix00225', 'Smix00015'), ('Smix00253', 'Smix00021'), ('Sarmm00039', 'Sarmm00006')):
    for r in SeqIO.parse(f'{V}/solos/stacked/{old}.stacked.fa', 'fasta'):
        if not r.id.startswith('m'): continue
        u = str(r.seq).replace('-', '').upper()
        if len(u) < 120: continue
        a23 = max(ident(u, v) for v in ag.values()); a6 = max(ident(u, ag[k]) for k in six)
        print(new, r.id.split('|')[0], f'agilis best of 23: {a23:.0f}  best of the 6 used: {a6:.0f}  CLsat3.2: {ident(u, cons["CLsat3.2"]):.0f}  CLsat3.1: {ident(u, cons["CLsat3.1"]):.0f}')
