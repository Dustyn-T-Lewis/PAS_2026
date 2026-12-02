# 00_Setup

Files every script needs before it starts. Nothing here runs on its own.

| Folder | Holds |
|---|---|
| [`Input`](Input/README.md) | the DIA-NN report, sample sheet, phenotypes, MitoCarta 3.0, CORUM 5.3 and STRING v12 |
| [`Shared_functions`](Shared_functions/README.md) | R code sourced by more than one script |
| [`Schematics`](Schematics/) | the spec behind `pipeline.png` |

`Schematics/pipeline/` holds `SPEC.md` (every label drawn), `EVIDENCE.md` (the source of each element) and `DONOTDRAW.md`. The design image in Supplementary Figure 1A has its own spec, in `03_Figures/Figure_1/assets/design_spec/`.
