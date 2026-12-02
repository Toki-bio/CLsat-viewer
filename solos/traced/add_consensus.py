"""Turn each cross-assembly alignment to the consensus orientation (minus-strand copies flipped; ids in traced/flipped.txt) and add the tiled sub-subfamily consensus as the LAST row of each cross-assembly alignment (traced/<id>.aln.fa).
No realignment: the consensus is placed through its existing pairwise alignment with the source copy (aln/<id>.fa,
row 1 = tiled consensus, row 2 = copy with 300-bp flanks); consensus bases that face a gap in the copy become new
columns, gap-filled in every other row. The source row stays first, so the BED builder (boundaries/make_beds.py,
which reads columns from row 1) must be rerun afterwards. Owner request 2026-12-01."""
import glob, os
from Bio import SeqIO
from Bio.Seq import Seq
H = os.path.dirname(os.path.abspath(__file__))
os.chdir(os.path.dirname(H))
rc = lambda s: str(Seq(s).reverse_complement())
done = skipped = 0; flipped = []
for fn in sorted(glob.glob('traced/*.aln.fa')):
    i = os.path.basename(fn).split('.')[0]
    recs = [r for r in SeqIO.parse(fn, 'fasta') if not r.id.endswith('_consensus_tiled')]   # rerunnable
    keep = [c for c in range(len(recs[0].seq)) if any(str(r.seq)[c] != '-' for r in recs)]   # drop columns empty in all genome rows (rerun)
    for r in recs: r.seq = Seq(''.join(str(r.seq)[c] for c in keep))
    src = str(recs[0].seq)
    pw = list(SeqIO.parse(f'aln/{i}.fa', 'fasta')); a, b = str(pw[0].seq), str(pw[1].seq)
    if b.replace('-', '').upper() != src.replace('-', '').upper():          # minus-strand copy: flip the whole alignment
        for r in recs: r.seq = Seq(rc(str(r.seq)))                          # (case kept) to the consensus orientation
        src = str(recs[0].seq); flipped.append(i)
    if b.replace('-', '').upper() != src.replace('-', '').upper():
        print('skip (source differs)', i); skipped += 1; continue
    # per source residue: consensus base facing it, and consensus-only bases inserted before it
    face, before, k, pend = [], [], 0, []
    for x, y in zip(a, b):
        if y == '-':
            if x != '-': pend.append(x)
            continue
        before.append(pend); pend = []; face.append(x); k += 1
    tail = pend
    rows = [[] for _ in recs]; cons = []
    r = 0
    for c in range(len(src)):
        if src[c] != '-':
            for x in before[r]:                                   # new consensus-only columns
                cons.append(x)
                for row in rows: row.append('-')
            cons.append(face[r]); r += 1
        else:
            cons.append('-')
        for row, rec in zip(rows, recs): row.append(str(rec.seq)[c])
    for x in tail:
        cons.append(x)
        for row in rows: row.append('-')
    name = pw[0].id
    with open(fn, 'w', encoding='utf-8', newline='\n') as f:
        for rec, row in zip(recs, rows): f.write(f'>{rec.description}\n{"".join(row)}\n')
        f.write(f'>{name}\n{"".join(cons).upper()}\n')
    done += 1
open('traced/flipped.txt', 'w', encoding='utf-8', newline='\n').write(''.join(x + '\n' for x in flipped))
print('consensus added to', done, 'alignments; flipped to consensus orientation', len(flipped), '; skipped', skipped)
