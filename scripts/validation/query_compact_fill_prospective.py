#!/usr/bin/env python3
"""Record the preregistered RCSB component search, distinguishing 204/errors."""
import hashlib
import json
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

URL = 'https://search.rcsb.org/rcsbsearch/v2/query'


def terminal(attribute, operator, value):
    return {'type': 'terminal', 'service': 'text_chem',
            'parameters': {'attribute': attribute, 'operator': operator, 'value': value}}


request = {'query': {'type': 'group', 'logical_operator': 'and', 'nodes': [
    terminal('rcsb_chem_comp_info.initial_release_date', 'greater_or_equal', '2026-12-06'),
    terminal('chem_comp.type', 'exact_match', 'NON-POLYMER'),
    terminal('chem_comp.formula_weight', 'range',
             {'from': 150, 'to': 800, 'include_lower': True, 'include_upper': True}),
]}, 'return_type': 'mol_definition', 'request_options': {'return_all_hits': True}}
encoded = (json.dumps(request, sort_keys=True, separators=(',', ':')) + '\n').encode()
started = datetime.now(timezone.utc).isoformat()
proc = subprocess.run(['curl', '--silent', '--show-error', '--max-time', '60',
                       '-H', 'Content-Type: application/json', '--data-binary', '@-',
                       '--write-out', '\nHTTP_STATUS:%{http_code}', URL], input=encoded, capture_output=True)
body, marker, status = proc.stdout.rpartition(b'\nHTTP_STATUS:')
if not marker or proc.returncode != 0 or status not in (b'200', b'204'):
    raise RuntimeError(f'RCSB query failed: exit={proc.returncode}, status={status!r}, stderr={proc.stderr.decode(errors="replace")[:500]}')
if status == b'204':
    if body.strip():
        raise ValueError('HTTP 204 unexpectedly contained a body')
    hits = []
else:
    response = json.loads(body)
    if 'result_set' not in response or 'total_count' not in response:
        raise ValueError('HTTP 200 response lacks result_set or total_count')
    hits = response['result_set']
    if response['total_count'] != len(hits) or len({hit['identifier'] for hit in hits}) != len(hits):
        raise ValueError('response is incomplete or contains duplicate IDs')
directory = Path(sys.argv[1])
directory.mkdir(parents=True, exist_ok=True)
for name, content in [('search-request.json', encoded), ('search-response.bin', body)]:
    with (directory / name).open('xb') as stream:
        stream.write(content)
metadata = {'started_utc': started, 'completed_utc': datetime.now(timezone.utc).isoformat(),
            'url': URL, 'status': int(status), 'count': len(hits),
            'request_sha256': hashlib.sha256(encoded).hexdigest(),
            'response_sha256': hashlib.sha256(body).hexdigest(),
            'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
with (directory / 'search-metadata.json').open('x') as stream:
    json.dump(metadata, stream, indent=2, sort_keys=True)
    stream.write('\n')
print(json.dumps(metadata, sort_keys=True))
