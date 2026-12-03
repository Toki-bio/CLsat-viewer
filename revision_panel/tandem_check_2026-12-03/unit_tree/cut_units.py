# Cut CLsat3 units from array stretches and collect single-copy units + outgroups for one unit tree.
# Arrays: local alignment (ssearch-like scores) of the stretch, best strand, against the CLsat3 consensus tiled 20x;
# a unit = stretch bases between two passes through consensus position 1 (insertions kept). Kept: >=120 of 146
# consensus positions covered. Each unit is also scored against CLsat3.1 and CLsat3.2 (best sub-subfamily label).
import sys, glob, re
from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq
D = sys.argv[1]; VIEW = sys.argv[2]; OUT = sys.argv[3]
cons = {r.id: str(r.seq).upper().replace('-', '') for r in SeqIO.parse(f'{VIEW}/solos/subsubfamily_consensuses_AAAGAAG.fasta', 'fasta')}
fam3 = 'AAAGAAGCTCGTTCGGATGTCTTTCTGTTTTCTAAGCTTCATTTGAGCTTCTTTGCGTCAATTTGCACTCCAGACTCAAAAACGGCTCTCTTTTGAAAGGAACACCAAAGAAGCTTGTTCGTGTGTTTCCCATGCATTTCCAGCCC'
L = len(fam3)
al = PairwiseAligner(mode='local', match_score=2, mismatch_score=-2, open_gap_score=-16, extend_gap_score=-3)
def sub_label(u):
    sc = {k: al.score(u, cons[k]) for k in ('CLsat3.1', 'CLsat3.2')}
    return max(sc, key=sc.get), round(sc['CLsat3.1'] - sc['CLsat3.2'])
def cut(seq):
    tiled = fam3 * 20; best = None
    for s in (seq, str(Seq(seq).reverse_complement())):
        a = al.align(s, tiled)[0]
        if best is None or a.score > best[0].score: best = (a, s)
    a, s = best
    units = []; cur = None; covered = set(); same = 0
    qa, ta = a[0], a[1]   # aligned strings with gaps
    tpos = a.aligned[1][0][0]
    for x, y in zip(qa, ta):
        if y != '-':
            p = tpos % L; tpos += 1
            if p == 0:
                if cur is not None: units.append((cur, len(covered), same))
                cur = ''; covered = set(); same = 0
            if cur is not None and x != '-':
                cur += x; covered.add(p); same += (x == y)
        elif cur is not None and x != '-':
            cur += x
    return units
out = open(OUT, 'w', encoding='utf-8', newline='\n'); n = {}
for r in SeqIO.parse(f'{D}/stretches.fa', 'fasta'):
    grp, loc, g = r.id.split('|'); k = 0
    for u, cov, same in cut(str(r.seq).upper()):
        if cov < 120: continue
        k += 1; lab, d = sub_label(u)
        out.write(f'>{grp}|{loc}|{g}|u{k:02d}|{lab}|id{100*same/cov:.0f}\n{u}\n')
    n[r.id] = k
# single copies (outside the catalogue): stacked monomer rows, CLsat3 only
for f in sorted(glob.glob(f'{VIEW}/solos/stacked/*.stacked.fa')):
    recs = list(SeqIO.parse(f, 'fasta')); sub = recs[0].id.replace('_consensus', '')
    if not sub.startswith('CLsat3'): continue
    sid = f.split('/')[-1].split('.')[0]
    for r in recs[1:]:
        m = re.match(r'm(\d+)_(\d+)of146_(\d+)pct\|(\w+)', r.id)
        if not m or int(m.group(2)) < 120: continue
        g = m.group(4); grp = 'VS' if g in ('val', 'unv', 'armf') else 'MS' if g in ('mix', 'armm') else 'XS'
        u = str(r.seq).replace('-', '').upper(); lab, d = sub_label(u)
        out.write(f'>{grp}|{sid}|{g}|m{m.group(1)}|{lab}|id{m.group(3)}\n{u}\n'); n[grp] = n.get(grp, 0) + 1
# outgroups
for k in ('CLsat1.1', 'CLsat2', 'CLsat4'):
    out.write(f'>OUT|{k}_consensus\n{cons[k]}\n')
for r in SeqIO.parse(f'{VIEW}/outgroup_agilis/Lagilis_147bp_arrays_monomers.aln.fa', 'fasta'):
    if re.search(r'_m\d+$', r.id):
        u = str(r.seq).replace('-', '').upper()
        if len(u) >= 120: out.write(f'>OUT|Lagilis|{r.id.split("_")[-1]}|{r.id.split(":")[1].split("_")[0]}\n{u}\n'); n['agilis'] = n.get('agilis', 0) + 1
out.close()
for k, v in n.items(): print(k, v)
