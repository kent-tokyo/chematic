#!/usr/bin/env python3
"""Measure warm-cache child reads on macOS; peak RSS is reported in bytes."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import tempfile
import time


def sha256(path):
    h = hashlib.sha256()
    with path.open('rb') as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def run_child(args):
    with tempfile.TemporaryFile() as output:
        start = time.monotonic()
        pid = os.fork()
        if pid == 0:
            os.dup2(output.fileno(), 1)
            os.execv(args[0], args)
        _, status, usage = os.wait4(pid, 0)
        elapsed = time.monotonic() - start
        if os.waitstatus_to_exitcode(status):
            raise RuntimeError(f'child failed: {args}')
        output.seek(0)
        return {'seconds': elapsed, 'max_rss_bytes': usage.ru_maxrss,
                'output': output.read().decode('utf-8').strip()}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--executable', type=Path, required=True)
    parser.add_argument('--input-dir', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if platform.system() != 'Darwin':
        raise SystemExit('This measurement specifies macOS ru_maxrss units')
    executable = str(args.executable.resolve(strict=True))
    cases = []
    for kind in ('trr', 'dcd'):
        for frames in (1000, 20000):
            path = args.input_dir / f'{kind}-{frames}.bin'
            command = [executable, 'read', kind, str(path), str(frames), '1000']
            subprocess.run(command, check=True, stdout=subprocess.DEVNULL)
            runs = [run_child(command) for _ in range(3)]
            cases.append({'format': kind, 'frames': frames, 'atoms': 1000,
                          'file_size': path.stat().st_size, 'file_sha256': sha256(path),
                          'runs': runs})
    args.output.write_text(json.dumps({'platform': platform.platform(), 'cases': cases},
                                      indent=2) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
