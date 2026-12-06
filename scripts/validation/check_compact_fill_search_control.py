#!/usr/bin/env python3
"""Check that an earlier-date control returns hits; never select its results."""
import copy
import hashlib
import json
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

directory = Path(sys.argv[1])
request = copy.deepcopy(json.loads((directory / 'search-request.json').read_bytes()))
nodes = request['query']['nodes']
if nodes[0]['parameters']['value'] != '2026-12-06':
    raise ValueError('unexpected registered date')
nodes[0]['parameters']['value'] = '2026-11-01'
request['request_options'] = {'paginate': {'start': 0, 'rows': 1}}
encoded = (json.dumps(request, sort_keys=True, separators=(',', ':')) + '\n').encode()
started = datetime.now(timezone.utc).isoformat()
proc = subprocess.run(['curl', '--silent', '--show-error', '--max-time', '60',
                       '-H', 'Content-Type: application/json', '--data-binary', '@-',
                       '--write-out', '\nHTTP_STATUS:%{http_code}',
                       'https://search.rcsb.org/rcsbsearch/v2/query'], input=encoded, capture_output=True)
body, marker, status = proc.stdout.rpartition(b'\nHTTP_STATUS:')
if not marker or proc.returncode != 0 or status != b'200':
    raise RuntimeError(f'control query failed: exit={proc.returncode}, status={status!r}, stderr={proc.stderr.decode(errors="replace")[:500]}')
response = json.loads(body)
count = response.get('total_count')
if not isinstance(count, int) or count <= 0 or len(response.get('result_set', [])) != 1:
    raise ValueError('control query returned no valid positive count')
metadata = {'started_utc': started, 'completed_utc': datetime.now(timezone.utc).isoformat(),
            'status': int(status), 'total_count': count, 'returned_records': 1,
            'purpose': 'endpoint and query-operator control only; no candidate selected',
            'request_sha256': hashlib.sha256(encoded).hexdigest(),
            'response_sha256': hashlib.sha256(body).hexdigest(),
            'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
for name, value in [('control-request.json', encoded), ('control-response.json', body),
                    ('control-metadata.json', (json.dumps(metadata, indent=2, sort_keys=True) + '\n').encode())]:
    with (directory / name).open('xb') as stream:
        stream.write(value)
print(json.dumps(metadata, sort_keys=True))
