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
scaffolds out. Results of this model on it
(`validation/results/nmr_frozen_eval-v1.json`):

| | Measured shifts | With a prediction | Mean absolute error of those |
|---|---|---|---|
| 13C | 32,855 | 99.70% | 3.22 ppm |
| 1H | 15,964 | 95.23% | 0.32 ppm |

The error covers only shifts that have a prediction, so compare models on both
columns: leaving out difficult atoms lowers the error too. Of the 761 1H shifts
without one, 681 belong to hydrogens on N, O or Si, which the model does not
estimate by design. The errors are higher than on the general set (2.75 and
0.26 ppm). Measure with `scripts/validation/nmr_frozen_eval.py measure`.
