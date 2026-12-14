# Manuscript

The figures, tables and legends are written by the figure scripts on every run; edit the scripts and the legend files in `03_Figures/`, not these copies. The manuscript text is written by hand and no script touches it.

- `Main_Figures/`: Figures 1 and 2, PDF and PNG.
- `Supplementary_Figures/`: S1 and S2 Figures, captioned A4 PDFs.
- `Supplementary_Tables/`: S1 and S2 Tables, one workbook per main figure with an index, one sheet per panel with data and the full results.
- `figure_legends.txt`, `supplementary_legends.txt`: the legends with every number filled in from the data.
- `PAS_Manuscript.md`: the proteomics Methods, Results, references and Supplemental File Appendix, laid out like the submitted HRvLR manuscript (Introduction and Discussion are written elsewhere). Results are reported in two tiers, FDR ≤ 0.05 and nominal p ≤ 0.05, the second as exploratory. Wet-lab protocols are outside its scope. Every number comes from the step workbooks or S1 and S2 Tables; rerun the pipeline before changing one. The figure legends are copies of `figure_legends.txt`; paste them again if a rerun changes a number. References were checked against Crossref on 2026-12-14 for authors, title, journal, volume, issue and pages.
- `PAS_Manuscript.docx`: the same text for co-authors, exported with `pandoc Manuscript/PAS_Manuscript.md --reference-doc Manuscript/reference.docx -o Manuscript/PAS_Manuscript.docx`. Edit the markdown and export again.
- `reference.docx`: the Word styles of the HRvLR submission (US Letter, Cambria 11 pt, justified, indented paragraphs, bold section and bold-italic subsection headings).
