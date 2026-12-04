import hashlib,json,pathlib,platform,sys,urllib.request,zipfile
root=pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else '/work'); site=root/'site'; site.mkdir(exist_ok=True)
manifest={'platform':platform.platform(),'machine':platform.machine(),'python':sys.version,'wheels':[]}
for package,version in [('chematic','1.2.13'),('rdkit','2026.9.3'),('numpy','2.5.5')]:
    files=list(root.glob(package+'-'+version+'-*.whl'))
    if len(files)!=1:raise RuntimeError(f'{package}: expected exactly one wheel, got {len(files)}')
    wheel=files[0]; digest=hashlib.sha256(wheel.read_bytes()).hexdigest()
    with urllib.request.urlopen(f'https://pypi.org/pypi/{package}/{version}/json',timeout=30) as response:
        metadata=json.load(response)
    matches=[x for x in metadata['urls'] if x['filename']==wheel.name]
    if len(matches)!=1 or matches[0]['digests']['sha256']!=digest:raise ValueError(f'{wheel.name}: PyPI hash mismatch')
    manifest['wheels'].append({'filename':wheel.name,'sha256':digest,'pypi_sha256':matches[0]['digests']['sha256']})
    with zipfile.ZipFile(wheel) as archive:archive.extractall(site)
(root/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
print(json.dumps(manifest,indent=2))
