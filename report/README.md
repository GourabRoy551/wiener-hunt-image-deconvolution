# Final TP1--TP2 report

The compiled report is **15 pages**, including the cover and references, with 10 figures, 8 tables, 27 numbered equations and 5 bibliography entries. All pages were rendered and visually inspected.

Course: **Image reconstruction**  
Team: **Olena Mikhailova, Narmeen Sabah Siddiqui, Gourab Roy, Ai Yamamoto**

- `Wiener_Hunt_TP1_TP2_Report.tex`: main LaTeX source.
- `Wiener_Hunt_TP1_TP2_Report.pdf`: compiled submission report.
- `references.bib`: the two course handouts, supplied MATLAB materials, and verified methodological references.
- `figures/`: scientific figures generated in MATLAB from the verified lab data.
- `tables/`: LaTeX table fragments generated directly from measured JSON/CSV outputs.
- `scripts/`: optional regeneration scripts.
- `build_report.ps1`: reproducible PDF build; compilation details are kept in `build/`.

Keep the `.tex`, `.bib`, `tables/` and `figures/` together. The report can be compiled independently of the raw datasets once those assets are present:

```powershell
.\build_report.ps1
```

Equivalent commands from this folder:

```powershell
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build Wiener_Hunt_TP1_TP2_Report.tex
bibtex build/Wiener_Hunt_TP1_TP2_Report
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build Wiener_Hunt_TP1_TP2_Report.tex
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build Wiener_Hunt_TP1_TP2_Report.tex
```

The build script copies the final PDF from `build/` to this folder. Tables can be regenerated with Python's standard library by running `scripts/build_tables.py`. Figures can be regenerated in MATLAB with `addpath('scripts'); export_report_figures` from this folder. These regeneration steps read the existing Lab1 and Lab2 outputs and the supplied data; they do not overwrite the original DOCX or lab work.

The text covers all eight TP1 questions, the six mandatory TP2 questions, optional TP2 Q7, implementation and results. It incorporates the mathematical qualifications identified during verification: the Laplacian precision is L' L, hierarchical and fixed-precision means are distinguished, and finite-run uncertainty is reported with convergence diagnostics.
