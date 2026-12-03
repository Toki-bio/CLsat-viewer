# Why do L. agilis units sit inside a clade of Darevskia CLsat3.2 single copies? Pairwise identities, no tree model.
# Identity = matches / aligned columns of a global alignment (end gaps free), best strand.
import sys, collections, statistics as st
import math
def nmax(v):
    v = [x for x in v if not math.isnan(x)]
    return max(v) if v else float("nan")
def nmed(v):
    v = [x for x in v if not math.isnan(x)]
    return st.median(v) if v else float("nan")
from Bio import SeqIO, Phylo
from Bio.Seq import Seq
from Bio.Align import PairwiseAligner
al = PairwiseAligner(mode='global', match_score=2, mismatch_score=-2, open_gap_score=-16, extend_gap_score=-3)
al.end_gap_score = 0
loc = PairwiseAligner(mode='local', match_score=2, mismatch_score=-2, open_gap_score=-16, extend_gap_score=-3)
def ident1(a, b):
    x = al.align(a, b)[0]; cols = [(p, q) for p, q in zip(x[0], x[1]) if p != '-' and q != '-']
    return 100 * sum(p == q for p, q in cols) / max(1, len(cols)), len(cols)
def ident(a, b):
    # local alignment of unit a against b written twice (any start point), best strand; >= 110 aligned columns
    best = None
    for bb in (b + b, str(Seq(b).reverse_complement()) * 2):
        x = loc.align(a, bb)[0]; cols = [(p, q) for p, q in zip(x[0], x[1]) if p != '-' and q != '-']
        r = (100 * sum(p == q for p, q in cols) / max(1, len(cols)), len(cols))
        if best is None or x.score > best[2]: best = (r[0], r[1], x.score)
    return best[0] if best[1] >= 100 else float('nan')
seqs = {r.id.replace('|', '_'): str(r.seq).upper() for r in SeqIO.parse(sys.argv[1], 'fasta')}
VIEW = sys.argv[3]
cons = {r.id: str(r.seq).upper().replace('-', '') for r in SeqIO.parse(f'{VIEW}/solos/subsubfamily_consensuses_AAAGAAG.fasta', 'fasta')}
t = Phylo.read(sys.argv[2], 'newick'); t.root_with_outgroup('OUT_CLsat2_consensus')
name = lambda n: n.replace('_R_', '')
ag = [x for x in t.get_terminals() if 'Lagilis' in x.name]
# the clade of 31 tips (UFBoot 95) that holds the agilis units: smallest clade with agilis and >= 28 tips
cl = min((c for c in t.get_nonterminals() if all(c.is_parent_of(a) for a in ag) and len(c.get_terminals()) >= 28),
         key=lambda c: len(c.get_terminals()))
inclade = {name(x.name) for x in cl.get_terminals()}
print(f'agilis clade: {len(inclade)} tips, UFBoot {cl.confidence}')
A = [n for n in seqs if 'Lagilis' in n]
solo_in = [n for n in inclade if n[:2] in ('VS', 'MS')]
solo_out = [n for n in seqs if n[:2] in ('VS', 'MS') and n not in inclade]
arr = [n for n in seqs if n[:3] in ('V31', 'V32', 'M31', 'M32')]
print('solos in clade', len(solo_in), 'solos outside', len(solo_out), 'array units', len(arr))
print('\n1) each agilis unit vs: consensuses | nearest solo in clade | nearest solo outside | nearest array unit | other agilis (median)')
for a in A:
    c = {k: ident(seqs[a], cons[k]) for k in ('CLsat1.1', 'CLsat2', 'CLsat3.1', 'CLsat3.2', 'CLsat4')}
    si = nmax(ident(seqs[a], seqs[s]) for s in solo_in); so = nmax(ident(seqs[a], seqs[s]) for s in solo_out)
    ar = nmax(ident(seqs[a], seqs[s]) for s in arr); oa = nmed(ident(seqs[a], seqs[b]) for b in A if b != a)
    print(a.split('_')[2], ' '.join(f'{k}={v:.0f}' for k, v in c.items()), f'| in {si:.0f} | out {so:.0f} | array {ar:.0f} | agilis {oa:.0f}')
print('\n2) median identity to the L. agilis units (best of 6) and to the CLsat3.2 consensus')
for lab, grp in (('solos in clade', solo_in), ('solos outside', solo_out), ('array units', arr)):
    ta = [nmax(ident(seqs[s], seqs[a]) for a in A) for s in grp]
    tc = [ident(seqs[s], cons['CLsat3.2']) for s in grp]
    print(f'{lab:15s} n={len(grp):3d}  to agilis median {nmed(ta):.1f} (range {min(x for x in ta if x==x):.0f}-{max(x for x in ta if x==x):.0f})   to CLsat3.2 cons median {nmed(tc):.1f} (range {min(x for x in tc if x==x):.0f}-{max(x for x in tc if x==x):.0f})')
print('\n3) solos in clade, one by one: to nearest agilis, to CLsat3.2 cons, to CLsat3.1 cons')
for s in sorted(solo_in):
    print(s, f'{nmax(ident(seqs[s], seqs[a]) for a in A):.0f}', f'{ident(seqs[s], cons["CLsat3.2"]):.0f}', f'{ident(seqs[s], cons["CLsat3.1"]):.0f}')
