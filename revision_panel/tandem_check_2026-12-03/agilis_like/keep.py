# Keep flank rows only when they are repeat units: >= 65% identity (>= 100 aligned columns, local, against the target
# written twice, better strand) to any L. agilis unit or to the CLsat3.2 consensus. Monomer rows and candidates always kept.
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
    return best[0] if best[1] >= 100 else 0
R = list(SeqIO.parse('in.fa', 'fasta'))
ref = [str(r.seq).upper() for r in R if r.id.startswith('Lagilis') or r.id == 'CLsat3.2_consensus']
out = open('in2.fa', 'w', encoding='utf-8', newline='\n')
for r in R:
    s = str(r.seq)
    if 'flank' in r.id:
        b = max(ident(s.upper(), t) for t in ref)
        print(r.id, len(s), f'{b:.0f}', 'kept' if b >= 65 else 'dropped')
        if b < 65: continue
    out.write(f'>{r.id}\n{s}\n')
out.close()
