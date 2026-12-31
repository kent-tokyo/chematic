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

Measured errors: `validation/results/nmr_shift_model-nmrexp-4.json`.

A fixed set of molecules with scaffolds that the fit has not seen is in
`validation/nmr_frozen_eval_v1.json`, and the training script leaves those
scaffolds out. Errors of this model on it:
`validation/results/nmr_frozen_eval-v1.json` (13C 3.22 ppm, 1H 0.32 ppm mean
absolute error; higher than on the general set, 2.75 and 0.26). Measure with
`scripts/validation/nmr_frozen_eval.py measure`.
