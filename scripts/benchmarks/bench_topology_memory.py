"""Report process peak RSS before and after a descriptor call on a 999-atom ring."""
import json
import resource
import sys
import chematic

operation = sys.argv[1]
mol = chematic.from_smiles('C1' + 'C' * 997 + 'C1')
before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
value = getattr(mol, operation)
if callable(value):
    value = value()
after = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
print(json.dumps({'operation': operation, 'before': before, 'after': after, 'delta': after - before, 'value': value}))
