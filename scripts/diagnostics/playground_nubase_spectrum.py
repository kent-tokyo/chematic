"""Smoke-test the Playground with a web WASM package: pass PKG_DIR [CHROME_PATH]."""
import functools
import http.server
import threading
import sys
from pathlib import Path
from playwright.sync_api import sync_playwright

root = Path(__file__).resolve().parents[2] / 'demo'
pkg = Path(sys.argv[1]).resolve()
chrome = sys.argv[2] if len(sys.argv) > 2 else None

class Handler(http.server.SimpleHTTPRequestHandler):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, directory=str(root), **kwargs)

    def translate_path(self, path):
        clean = path.split('?', 1)[0]
        if clean.startswith('/pkg/'):
            return str(pkg / Path(clean).name)
        return super().translate_path(path)

server = http.server.ThreadingHTTPServer(('127.0.0.1', 0), Handler)
threading.Thread(target=server.serve_forever, daemon=True).start()
try:
    with sync_playwright() as p:
        browser = p.chromium.launch(headless=True, executable_path=chrome)
        page = browser.new_page(viewport={'width': 390, 'height': 844})
        page.goto(f'http://127.0.0.1:{server.server_port}/', wait_until='domcontentloaded')
        page.wait_for_function('!!window.chemWasm', timeout=60000)
        page.locator('#smiles-input').fill('[52Ca]')
        page.locator('#btn-calc').click()
        page.locator('#isotope-generate').click()
        page.wait_for_function("document.querySelector('#isotope-status').dataset.key === 'isotope.ready'", timeout=15000)
        assert not page.locator("#isotope-output").is_hidden()
        page.wait_for_timeout(500)  # The input debounce must not clear a completed calculation.
        assert not page.locator('#isotope-output').is_hidden()
        default_mass = page.locator('#isotope-peaks tr').first.locator('td').first.inner_text()
        assert default_mass == '51.9651', default_mass
        page.select_option('#isotope-mass-source', 'nubase2020')
        assert page.locator('#isotope-output').is_hidden()
        assert page.locator('#isotope-mass-source-note').is_visible()
        page.locator('#isotope-generate').click()
        page.wait_for_function("document.querySelector('#isotope-status').dataset.key === 'isotope.ready'", timeout=15000)
        assert not page.locator("#isotope-output").is_hidden()
        evaluated_mass = page.locator('#isotope-peaks tr').first.locator('td').first.inner_text()
        assert evaluated_mass == '51.963214', evaluated_mass
        page.select_option('#isotope-mode', 'approximate')
        page.locator('#isotope-generate').click()
        page.wait_for_function("document.querySelector('#isotope-status').dataset.key === 'isotope.ready'", timeout=15000)
        assert not page.locator("#isotope-output").is_hidden()
        assert page.locator('#isotope-peaks tr').first.locator('td').first.inner_text() == evaluated_mass
        assert page.locator('#isotope-approximation-note').is_visible()
        page.locator('[data-lang="ja"]').click()
        assert '天然存在比' in page.locator('#isotope-mass-source-note').inner_text()
        page.locator('[data-lang="zh"]').click()
        assert '天然丰度' in page.locator('#isotope-mass-source-note').inner_text()
        assert page.evaluate('document.documentElement.scrollWidth <= window.innerWidth')
        print('Playground mobile Chrome: default and NUBASE checked/approximate, reset, labels and languages passed')
        browser.close()
finally:
    server.shutdown()
    server.server_close()
