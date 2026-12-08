The TRR fixture and oracle JSON are from MolNova at commit
`a18063f00e4a76569d8d33eb48e16faf9dcab8c2`, under its MIT license.
Source: https://github.com/yangdw2024/MolNova/tree/a18063f00e4a76569d8d33eb48e16faf9dcab8c2/tests/fixtures/trajectory
The project's report identifies these as generated with MDAnalysis/libxdrfile.
SHA-256 TRR: `9e4ff6bf0b8b73228ed038f3943f6f78d424afb4d7242dc44e84a6a43c41d9e6`
SHA-256 JSON: `990427356ce42a05792a4399486a3568091bfb3dbc3319a443256924763b00b9`

XTC `mda-20.xtc` and `xtc-oracle.json` are from the same source and license.
Their SHA-256 values are `5192d385ab5516fce5a39597022b99d3ec76c20350490b7b2a7b1d5b915ec35b`
and `f75c74ed2bef37cd19025d76a9a897c7e84ace6b0e1e3f5a955606ed4e727b11`.
The 9/10/11-atom `mda-*.xtc` and `mda-boundary.json` were generated and
read back by `generate_xtc_mda.py` using MDAnalysis 2.11.0 and NumPy 2.5.5.
SHA-256: 9 `1c28a23f946c154baed30f7463d5fae49223b4c08f521f0eba14db6678306258`,
10 `23038b86746cc4570173628ae68d29109aac702c9a5667266ec8dad2fd9b117e`,
11 `d88ba603293e2477e738a13eb1b7a02c60a1879f5376bfcefd2f25630e541097`,
JSON `2d2b237e7277d905f15285d56a503ce8a1a71c392ce38d3b43788712ae05fda0`.

The MolNova 10-atom `golden_10atoms_3frames.xtc` was excluded: on this host
MDAnalysis 2.11.0 read-back differed from its supplied oracle by up to 10.46 Å
in the first frame and the Python process terminated abnormally after reading.
This observation is specific to that fixture and environment.
The DCD fixture and oracle JSON are from MolNova at commit
`a18063f00e4a76569d8d33eb48e16faf9dcab8c2`, under its MIT license.
Source: https://github.com/yangdw2024/MolNova/tree/a18063f00e4a76569d8d33eb48e16faf9dcab8c2/tests/fixtures/trajectory
The project's report identifies the fixtures as generated with MDAnalysis.
SHA-256 DCD: `7660041d393e8afe665746f707e6363a1ec605785ed3ce15bf186e3e5fc31d0d`
SHA-256 JSON: `990427356ce42a05792a4399486a3568091bfb3dbc3319a443256924763b00b9`
