"""Compare the temporary production DgField diagnostic with the standalone baseline."""
import json, subprocess, sys
rows = [json.loads(line) for line in open(sys.argv[1])]
production = {}
for line in open(sys.argv[2]):
    if line.startswith('RESULT '):
        _, index, payload = line.split(' ', 2)
        production[int(index)] = json.loads(payload)
data = ''.join(' '.join([str(r['n'])] + r['bounds'] + r['coords']) + '\n' for r in rows)
lines = subprocess.check_output([sys.argv[3], '0'], input=data, text=True).splitlines()
assert len(production) == len(lines) == len(rows)
for line in lines:
    fields = line.split(); idx = int(fields[0]); actual = production[idx]
    assert float(fields[1]) == actual['energy']
    assert list(map(float,fields[2:])) == actual['gradient']
print(f'standalone baseline equals production for {len(rows)} inputs')
