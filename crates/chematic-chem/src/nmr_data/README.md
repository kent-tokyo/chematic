# NMR shift model tables

`c13.bin` and `h1.bin` hold the terms of the additive model in
`../nmr_predict.rs`.

They were fitted by `scripts/generators/train_nmr_shift_model.py` to
**NMRexp**, "A database of 3.37 million experimental NMR spectra",
<https://zenodo.org/records/17296666>, licensed
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) (checked on the
Zenodo record on 2026-12-24). The tables are derived from that data: peaks were
assigned to atoms by the fit, and only the fitted coefficients and error widths
are kept.

Measured errors: `validation/results/nmr_shift_model-nmrexp-3.json`.
