# Isomer truth run

Window CIP Validation Suite..v1.0, 276 molecules (259 with stereo), survivors 276.

| tool | items | correct | accuracy | flip | loss | false | constitution | failed | other |
|---|---|---|---|---|---|---|---|---|---|
| chematic | 6378 | 6366 | 99.81% | 0 | 12 | 0 | 0 | 0 | 0 |

## Per path

| tool | path | items | correct | non-correct |
|---|---|---|---|---|
| chematic | cdxml->mol | 507 | 505 | stereo_loss 2 |
| chematic | cdxml->smi | 507 | 505 | stereo_loss 2 |
| chematic | mol->cdxml | 530 | 530 |  |
| chematic | mol->mol3 | 530 | 528 | stereo_loss 2 |
| chematic | mol->smi | 530 | 528 | stereo_loss 2 |
| chematic | mol3->mol | 507 | 505 | stereo_loss 2 |
| chematic | mol3->smi | 507 | 505 | stereo_loss 2 |
| chematic | mol3d->smi | 552 | 552 |  |
| chematic | smi->cdxml | 552 | 552 |  |
| chematic | smi->mol | 552 | 552 |  |
| chematic | smi->mol3 | 552 | 552 |  |
| chematic | smi->smi | 552 | 552 |  |
