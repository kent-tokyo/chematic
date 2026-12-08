#!/usr/bin/env python3
"""Check full/minimal optional WASM exports and a Playground flow in a browser.

The Playground must come from the separately reviewed volume UI branch. The
WASM packages must be separately built web targets; this script does not build
or assert anything about published packages or a physical mobile device.
"""
import argparse
from functools import partial
import hashlib
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
import json
from pathlib import Path
import shutil
import tempfile
from threading import Thread

from playwright.sync_api import sync_playwright


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--demo', type=Path, required=True)
    ap.add_argument('--full', type=Path, required=True)
    ap.add_argument('--minimal', type=Path, required=True)
    ap.add_argument('--engine', choices=('chromium', 'firefox', 'webkit'), default='chromium')
    ap.add_argument('--chrome', type=Path, help='explicit Chrome executable for chromium')
    ap.add_argument('--output', type=Path, required=True)
    ap.add_argument('--mobile-screenshot', type=Path)
    args = ap.parse_args()
    if args.engine == 'chromium' and args.chrome is None:
        ap.error('chromium requires --chrome')
    if args.engine != 'chromium' and args.chrome is not None:
        ap.error('--chrome is supported only with chromium')
    demo_files = ('index.html', 'app.js', 'translations.js', 'styles.css')
    wasm_files = ('chematic_wasm.js', 'chematic_wasm_bg.wasm')
    hashes = {'demo': {n: sha(args.demo / n) for n in demo_files},
              'full': {n: sha(args.full / n) for n in wasm_files},
              'minimal': {n: sha(args.minimal / n) for n in wasm_files},
              'driver_sha256': sha(Path(__file__))}
    example = 'example\nexample\n0 0 0 0\n2 1 0 0\n2 0 1 0\n2 0 0 1\n-4 -3 -2 -1 1 2 3 4\n'
    lammps = ('ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\n'
              'ITEM: BOX BOUNDS pp pp pp\n0 1\n0 1\n0 1\n'
              'ITEM: ATOMS id x y z\n1 0.2 0.3 0.4\n')
    with tempfile.TemporaryDirectory(prefix='chematic-optional-browser-') as temp:
        root = Path(temp)
        shutil.copytree(args.demo, root / 'demo')
        for name in wasm_files:
            shutil.copy2(args.full / name, root / 'demo/pkg' / name)
        shutil.copytree(args.minimal, root / 'minimal')
        server = ThreadingHTTPServer(('127.0.0.1', 0), partial(SimpleHTTPRequestHandler, directory=str(root)))
        Thread(target=server.serve_forever, daemon=True).start()
        try:
            with sync_playwright() as p:
                launch = {'headless': True}
                if args.chrome is not None:
                    launch['executable_path'] = str(args.chrome)
                browser = getattr(p, args.engine).launch(**launch)
                page = browser.new_page(viewport={'width': 1280, 'height': 900}, locale='en-US', accept_downloads=True)
                errors = []
                page.on('pageerror', lambda error: errors.append(str(error)))
                page.goto(f'http://127.0.0.1:{server.server_port}/demo/', wait_until='domcontentloaded')
                page.locator('#loading-overlay.hidden').wait_for(timeout=120000)
                full = page.evaluate('''({cube, dump}) => {
                    const m = window.chemWasm;
                    const r = new m.TrajectoryRmsf(1);
                    r.push('[[0,0,0]]'); r.push('[[2,0,0]]');
                    const result = {valid_smiles: m.is_valid_smiles('CCO'),
                        cube_values: JSON.parse(m.cube_grid_json(cube)).values.length,
                        lammps_frames: JSON.parse(m.lammps_trajectory_to_json(dump)).length,
                        surface: typeof m.cube_tetrahedral_isosurface_json,
                        trajectory: typeof m.trajectory_aligned_rmsd,
                        frames: Number(r.frame_count()), rmsf: JSON.parse(r.rmsf_json())};
                    r.free(); return result;
                }''', {'cube': example, 'dump': lammps})
                assert full == {'valid_smiles': True, 'cube_values': 8, 'lammps_frames': 1,
                                'surface': 'function', 'trajectory': 'function',
                                'frames': 2, 'rmsf': [1.0]}, full
                minimal = page.evaluate('''async ({cube, dump}) => {
                    const m = await import('/minimal/chematic_wasm.js'); await m.default();
                    return {valid_smiles: m.is_valid_smiles('CCO'),
                        cube_values: JSON.parse(m.cube_grid_json(cube)).values.length,
                        lammps_frames: JSON.parse(m.lammps_trajectory_to_json(dump)).length,
                        surface: typeof m.cube_tetrahedral_isosurface_json,
                        trajectory: typeof m.trajectory_aligned_rmsd,
                        rmsf: typeof m.TrajectoryRmsf};
                }''', {'cube': example, 'dump': lammps})
                assert minimal == {'valid_smiles': True, 'cube_values': 8, 'lammps_frames': 1, 'surface': 'undefined',
                                   'trajectory': 'undefined', 'rmsf': 'undefined'}, minimal
                page.locator('#tc-data').click()
                page.locator('#tb-formats').click()
                page.locator('#formats-input').fill(example)
                page.locator('#btn-formats-parse').click()
                page.locator('#formats-surface-controls').wait_for(state='visible')
                page.locator('#formats-surface-level').fill('1.5')
                page.locator('#formats-surface-signed').check()
                page.locator('#formats-surface-draw').click()
                surface = page.locator('#formats-surface-status').inner_text()
                assert surface.startswith('20 '), surface
                canvas_pixels = page.locator('#formats-surface-canvas').evaluate('''e => {
                    const d=e.getContext('2d').getImageData(0,0,e.width,e.height).data;
                    let count=0; for(let i=3;i<d.length;i+=4) if(d[i]) count++; return count;
                }''')
                assert canvas_pixels > 0
                with page.expect_download() as download_info:
                    page.locator('#formats-surface-download').click()
                download = download_info.value
                obj = Path(download.path()).read_text()
                assert '\nv ' in obj and '\nf ' in obj and 'bohr' in obj
                page.locator('#formats-slice-axis').select_option('0')
                page.locator('#formats-slice-index').fill('0')
                page.locator('#formats-slice-draw').click()
                slice_status = page.locator('#formats-slice-status').inner_text()
                assert slice_status == 'min -4, max -1', slice_status
                page.set_viewport_size({'width': 390, 'height': 844})
                page.locator('#formats-surface-controls').scroll_into_view_if_needed()
                overflow = page.evaluate('document.documentElement.scrollWidth - document.documentElement.clientWidth')
                assert overflow <= 1, overflow
                if args.mobile_screenshot:
                    page.screenshot(path=str(args.mobile_screenshot))
                assert not errors, errors
                report = {'scope': 'headless local browser; combined unmerged snapshots; not published artifacts or physical device',
                          'engine': args.engine,
                          'hashes': hashes, 'browser': browser.version, 'full': full, 'minimal': minimal,
                          'surface_status': surface, 'surface_opaque_pixels': canvas_pixels,
                          'obj_filename': download.suggested_filename,
                          'obj_vertices': sum(line.startswith('v ') for line in obj.splitlines()),
                          'obj_faces': sum(line.startswith('f ') for line in obj.splitlines()),
                          'slice_status': slice_status, 'mobile_viewport_overflow_px': overflow,
                          'page_errors': errors}
                args.output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
                print(json.dumps(report, indent=2))
                browser.close()
        finally:
            server.shutdown()
            server.server_close()


if __name__ == '__main__':
    main()
