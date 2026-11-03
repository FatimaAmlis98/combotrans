# Data layout

| Folder | Content | Committed? |
|---|---|---|
| raw/ | original downloads/uploads, never modified (SHA-256 in manifests) | no |
| interim/ | rejected rows, mapping reports, side tables | no |
| processed/ | harmonised canonical tables per dataset | no |
| reference/ | curated registries, PK (with citations), targets | templates only |
| external/ | cached API responses with provenance | no |
| manifests/ | dataset manifests (JSON) | no |
| demo/ | SYNTHETIC DEMONSTRATION DATA — NOT EXPERIMENTAL EVIDENCE | yes |

Real data are not redistributed; see docs/data_sources.md for licences and how to obtain them.
