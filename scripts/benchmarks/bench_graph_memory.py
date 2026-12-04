#!/usr/bin/env python3
"""Report per-process RSS high-water marks for graph matrix calculations."""
import json
import resource
import sys
from chematic import rdkit_compat as C

n = int(sys.argv[1])
operation = sys.argv[2]
mol = C.MolFromSmiles('C' * n)
before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
if operation == 'adjacency':
    value = C.GetAdjacencyMatrix(mol)
elif operation == 'weighted':
    value = C.GetDistanceMatrix(mol, useBO=True)
else:
    value = C.GetDistanceMatrix(mol)
after = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
print(json.dumps({'atoms': n, 'operation': operation, 'before': before, 'after': after, 'delta': after-before, 'shape': value.shape}))
