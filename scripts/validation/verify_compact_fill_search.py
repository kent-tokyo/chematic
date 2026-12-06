#!/usr/bin/env python3
"""Verify saved preregistered RCSB search and positive-control evidence."""
import hashlib
import json
import sys
from pathlib import Path

root = Path(sys.argv[1])


def sha(data):
    return hashlib.sha256(data).hexdigest()


request = (root / 'search-request.json').read_bytes()
response = (root / 'search-response.bin').read_bytes()
meta = json.loads((root / 'search-metadata.json').read_bytes())
control_request = (root / 'control-request.json').read_bytes()
control_response = (root / 'control-response.json').read_bytes()
control_meta = json.loads((root / 'control-metadata.json').read_bytes())
if (sha(request) != meta['request_sha256'] or sha(response) != meta['response_sha256']
    or sha(control_request) != control_meta['request_sha256']
    or sha(control_response) != control_meta['response_sha256']):
    raise ValueError('request or response hash mismatch')
if (meta['status'] != 204 or meta['count'] != 0 or response or control_meta['status'] != 200
    or control_meta['total_count'] <= 0 or control_meta['returned_records'] != 1):
    raise ValueError('search or control did not produce the recorded outcomes')
if sha(Path('scripts/validation/query_compact_fill_prospective.py').read_bytes()) != meta['script_sha256']:
    raise ValueError('search script hash mismatch')
if sha(Path('scripts/validation/check_compact_fill_search_control.py').read_bytes()) != control_meta['script_sha256']:
    raise ValueError('control script hash mismatch')
query, control = json.loads(request), json.loads(control_request)
if query['query']['nodes'][0]['parameters']['value'] != '2026-12-06':
    raise ValueError('registered date changed')
if control['query']['nodes'][0]['parameters']['value'] != '2026-11-01':
    raise ValueError('unexpected control date')
control['query']['nodes'][0]['parameters']['value'] = '2026-12-06'
if (query['query'] != control['query'] or query['return_type'] != control['return_type']
    or query['request_options'] != {'return_all_hits': True}
    or control['request_options'] != {'paginate': {'start': 0, 'rows': 1}}):
    raise ValueError('control differs beyond date and pagination')
result = json.loads(control_response)
if result['total_count'] != control_meta['total_count'] or len(result.get('result_set', [])) != 1:
    raise ValueError('control response does not support metadata')
print(json.dumps({'registered_status': 204, 'registered_hits': 0,
                  'control_status': 200, 'control_total_count': control_meta['total_count']}, sort_keys=True))
