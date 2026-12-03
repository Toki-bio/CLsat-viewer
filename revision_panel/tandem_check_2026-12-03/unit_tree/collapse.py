# Print the rooted tree with single-group clades collapsed to "GROUP xN"; support in [] (UFBoot).
import sys, collections
from Bio import Phylo
t = Phylo.read(sys.argv[1], 'newick'); t.root_with_outgroup('OUT_CLsat2_consensus')
def grp(n):
    n = n.replace('_R_', '')
    if n.startswith('OUT'): return 'agilis' if 'Lagilis' in n else n.split('_')[1]
    g = n.split('_')[0]
    return g + ('(3.1)' if 'CLsat3.1' in n else '(3.2)')
def s(c):
    gs = {grp(x.name) for x in c.get_terminals()}
    if len(gs) == 1: return f'{gs.pop()} x{len(c.get_terminals())}'
    return '(' + ', '.join(s(k) for k in c.clades) + f')[{c.confidence:.0f}]' if c.confidence is not None else '(' + ', '.join(s(k) for k in c.clades) + ')'
print(s(t.root))
