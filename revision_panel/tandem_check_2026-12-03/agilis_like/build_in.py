# Input for the alignment "four L. agilis-like copies vs candidates", all rows in the CLsat frame (consensus start AAAGAAG).
# L. agilis: both 147-bp arrays re-cut from NC_046330.1:464006-483857 at CLsat3.2 consensus position 1 (local alignment
# against the consensus tiled 20x, best strand; same rule as the unit tree's cut_units.py). Copies: rows of the
# CLsat-viewer stacked views (already cut at consensus position 1), monomers upper case, flank units lower case.
import re
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Align import PairwiseAligner
V = 'C:/work/CLsat-viewer'
cons = {r.id: str(r.seq).upper().replace('-', '') for r in SeqIO.parse(f'{V}/solos/subsubfamily_consensuses_AAAGAAG.fasta', 'fasta')}
c32 = cons['CLsat3.2']; L = len(c32)
al = PairwiseAligner(mode='local', match_score=2, mismatch_score=-2, open_gap_score=-16, extend_gap_score=-3)
def cut(seq):
    best = None
    for s in (seq, str(Seq(seq).reverse_complement())):
        a = al.align(s, c32 * 20)[0]
        if best is None or a.score > best[0].score: best = (a, s)
    a, s = best; units = []; cur = None; cov = set()
    tpos = a.aligned[1][0][0]
    for x, y in zip(a[0], a[1]):
        if y != '-':
            p = tpos % L; tpos += 1
            if p == 0:
                if cur is not None: units.append((cur, len(cov)))
                cur = ''; cov = set()
            if cur is not None and x != '-': cur += x; cov.add(p)
        elif cur is not None and x != '-': cur += x
    return units
reg = str(next(SeqIO.parse(f'{V}/outgroup_agilis/NC_046330_464006_483857.fa', 'fasta')).seq).upper()
out = open('in.fa', 'w', encoding='utf-8', newline='\n')
out.write(f'>CLsat3.2_consensus\n{c32}\n>CLsat3.1_consensus\n{cons["CLsat3.1"]}\n')
n = 0
for a, b in ((466006, 467827), (479892, 481857)):
    for k, (u, cv) in enumerate(cut(reg[a - 464006: b - 464006 + 1]), 1):
        if cv >= 120: out.write(f'>Lagilis_{a}-{b}_m{k:02d}\n{u}\n'); n += 1
print('L. agilis units', n)
for old, new in (('Smix00073', 'Smix00002'), ('Smix00225', 'Smix00015'), ('Smix00253', 'Smix00021'), ('Sarmm00039', 'Sarmm00006')):
    for r in SeqIO.parse(f'{V}/solos/stacked/{old}.stacked.fa', 'fasta'):
        if r.id.startswith('CLsat'): continue
        u = str(r.seq).replace('-', '')
        if len(u) < 20: continue
        lab = r.id.split('|')[0]
        u = u.upper() if lab.startswith('m') else u.lower()
        out.write(f'>{new}_{lab}\n{u}\n')
out.close()
