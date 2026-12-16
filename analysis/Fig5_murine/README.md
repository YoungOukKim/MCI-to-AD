# Fig. 5 — Murine Validation

BXP-101, a multi-component NF-κB probe, modulates cognitive and molecular
phenotypes in an Aβ1–42 mouse model. (Used as a pharmacological probe, not a
PTGDS-specific intervention; no causal claim for PTGDS is made from these data.)

## Scripts

| File | Description |
|------|-------------|
| `Fig5_panels.R` | Generate individual panels A, B, C, E, F (no labels) |
| `Fig5_combine.R` | Assemble panels with labels into the final figure |

## Data

`data/murine/murine_behavioral_molecular_data.xlsx`

| Sheet | Panel | Contents |
|-------|-------|----------|
| Ab_Y-maze_summary | A | Spontaneous alternation (%) |
| Ab_PAT_summary | B | Passive avoidance retention latency |
| Ab_PCR_molecular | C, E, F | LCN2, TNF-α, IL-6, IL-1β, NGFR, BDNF, Keap1, APOE, ABCA1 |

> Panel D (LCN2/NGFR immunohistochemistry images) to be added upon completion.

## Usage
```r
Sys.setenv(MURINE_DATA = "data/murine/murine_behavioral_molecular_data.xlsx")
Sys.setenv(FIG5_OUT    = "output/Fig5")
source("analysis/Fig5_murine/Fig5_panels.R")
source("analysis/Fig5_murine/Fig5_combine.R")
```

## Groups

Sham / Aβ1–42 (20 μM, i.c.v.) / BXP-101 50/100/200/400 mg/kg / Donepezil 5 mg/kg
n = 8–10/group. One-way ANOVA + Tukey post-hoc.

---

## Two scripts, two purposes

| Script | What it does |
|--------|--------------|
| `Fig5_panels.R` + `Fig5_combine.R` | Draw panels directly from `murine_behavioral_molecular_data.xlsx`. |
| `Fig5_assemble.R` | Assembles the **published** Figure 5 from the eleven rendered panel images in `data/murine/panels/`. |

The panels of the published figure were exported from GraphPad Prism, so the
figure is assembled from image files rather than redrawn in R.

```r
# reproduce the published Figure 5
Rscript analysis/Fig5_murine/Fig5_assemble.R data/murine/panels output/Fig5 400
```

### Proof-stage revision (December 2026)

Output resolution was raised to 7200 x 6400 px (1016 dpi at 180 mm), which is
five times the resolution of the previously typeset file. Nothing else was
changed: panel order, relative widths, label positions, section title,
sub-titles and the significance footnote are all as published. The axis
lettering of the BDNF and NGFR panels is small because those two panels share
a narrower column than the others; raising the resolution is what makes it
legible.

---

## Data correction (December 2026)

`data/murine/murine_behavioral_molecular_data.xlsx` was rebuilt from the raw
records supplied by the collaborating laboratory. The previous version of that
file contained two errors:

- **Y-maze summary.** The spontaneous-alternation values did not match the
  published Figure 5A and could not be traced to any sheet of the raw data.
  They are now computed from the raw arm-entry sequences as
  `ABC triads / (total entries - 2) x 100`, which reproduces the published
  values (Sham 67.4, A-beta 53.3, ... , donepezil 66.7).
- **qPCR sheet.** The group labels were shifted by one column, so the Sham
  column was empty and every group carried the preceding group's values. The
  labels now match the raw data, and all nine markers agree with Figure 5C-F.

The passive-avoidance sheet was already correct and is unchanged in substance.

The workbook contains only the data used in Figure 5. The scopolamine-model and
novel-object-recognition experiments in the source records, and the NRF2 qPCR
block, are not part of this paper and are not included.

`Fig5_panels.R` was updated to match: the passive-avoidance sheet is no longer
read with `skip = 1`, and the panel A significance brackets now mark the
comparisons shown in the published figure (* vs Sham; # vs A-beta at 400 mg/kg
and donepezil).

