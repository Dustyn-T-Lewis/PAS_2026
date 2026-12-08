# Manuscript

The figures, tables and legends are written by the figure scripts on every run; edit the scripts and the legend files in `03_Figures/`, not these copies. The manuscript text is written by hand and no script touches it.

- `Main_Figures/`: Figures 1 to 3, PDF and PNG.
- `Supplementary_Figures/`: Supplementary Figures 1 to 4, captioned A4 PDFs.
- `Supplementary_Tables/`: Supplementary Tables 1 to 3, one workbook per main figure with an index, one sheet per panel with data and the full results.
- `figure_legends.txt`, `supplementary_legends.txt`: the legends with every number filled in from the data.
- `PAS_Manuscript.md`: the proteomics Methods, Results, Discussion and Conclusion. Results are reported in two tiers, FDR ≤ 0.05 and nominal p ≤ 0.05, the second as exploratory. Square brackets mark what the delivered files do not say.
- `PAS_Manuscript.docx`: the same text for co-authors, exported with `pandoc Manuscript/PAS_Manuscript.md -o Manuscript/PAS_Manuscript.docx`. Edit the markdown and export again.
