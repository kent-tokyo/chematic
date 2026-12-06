import json, subprocess, sys, time
sys.path.insert(0, 'scripts/benchmarks')
import fetch_pdb_recent_ligands as f

def http(url, payload=None, tries=4):
    args = ['curl', '--fail', '--silent', '--show-error', '--max-time', '60']
    if payload is not None:
        args += ['-H', 'Content-Type: application/json', '--data-binary', '@-']
    args.append(url)
    for attempt in range(tries):
        p = subprocess.run(args, input=json.dumps(payload).encode() if payload is not None else None, capture_output=True)
        if p.returncode == 0:
            return p.stdout
        if attempt == tries - 1:
            raise RuntimeError(p.stderr.decode(errors='replace'))
        time.sleep(2 ** attempt)

f.http = http
old = {r['comp_id'] for r in json.load(open('validation/benchmark_corpora/pdb-recent-ligands-2026h2-v1.manifest.json'))['rows']}
new_components = f.new_components
f.new_components = lambda since: [c for c in new_components(since) if c not in old]
sys.argv = ['fetch_pdb_recent_ligands.py', '--since', '2026-11-01', '--limit', '40', '--output', '/private/tmp/goal-pdb-new-candidates.sdf', '--manifest', '/private/tmp/goal-pdb-new-candidates.json']
f.main()
