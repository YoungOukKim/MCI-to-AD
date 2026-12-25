# ADNI-derived inputs for Supplementary Figure S7

Panels A and C of this figure are built from participant-level ADNI values.
Those are not redistributed here. Item 3 of the ADNI Data Use Agreement
prohibits redistribution of ADNI data in any manner, and data are distributed
only by the ADNI study website operated by LONI-IDA.

| File | Here | Contents |
|---|---|---|
| `FigS6_trend.csv` | yes | Fitted trend curves by MMSE and platform; aggregate. Panel B. |
| `FigS6_platform_cor.csv` | no | One row per participant: `RID`, `TMT_log2`, `Soma_log2`, `Group`. Panel A. |
| `FigS6_tmt_ptgds.csv` | no | One row per participant: `MMSE`, `PTGDS_final`. Panel C. |

## Building the two participant-level files

Investigators with an approved ADNI data use account can build both from the
ADNI download. Nothing else in this repository is needed.

**`FigS6_platform_cor.csv`** — CSF PTGDS measured on both platforms, for the
participants present in both:

- `RID` — participant identifier, as supplied by ADNI
- `TMT_log2` — PTGDS from the Emory CSF TMT-MS matrix (`EMORY_CSF_TMT_MS.csv`), log2
- `Soma_log2` — PTGDS from the SomaScan 7K CSF matrix
  (`CruchagaLab_CSF_SOMAscan7k_Protein_matrix_postQC_20230620.csv`), log2
- `Group` — clinical group at the matched visit (`CN`, `MCI`, `AD`), from `ADNIMERGE`

**`FigS6_tmt_ptgds.csv`** — the TMT-MS PTGDS series against cognition:

- `MMSE` — each participant's mean MMSE across available visits, from `ADNIMERGE`
- `PTGDS_final` — PTGDS from the Emory TMT-MS matrix, z-scored within batch

`analysis/FigS/FigS7_ADNI_CSF_crossplatform.R` reads both from `data/ADNI/`
(override with the `FIGS7_DATA` environment variable). Place them there and the
script reproduces Panels A and C as published. Panel B runs from the aggregate
file either way.

## Access

https://adni.loni.usc.edu — registration and the ADNI Data Use Agreement are
required.
