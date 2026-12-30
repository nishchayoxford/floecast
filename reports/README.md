# FloeCast technical report

- Reading copy: [`technical_report.pdf`](technical_report.pdf) and its [build receipt](technical_report.manifest.json)
- Editable source: [`technical_report.tex`](technical_report.tex) and [`references.bib`](references.bib)
- Generator: [`../scripts/build_report.py`](../scripts/build_report.py)

From the repository root, with FloeCast installed and the `figures` extra available, use `python scripts/build_report.py`. The compiler requires `latexmk`, `pdflatex`, `bibtex`, the standard packages listed at the start of the TeX file, and `pdfinfo` (Poppler). The build first checks the primary case/horizon/model matrix and result-manifest checksums. It checks the satellite and uncertainty products against the primary case and score tables, recomputes the main error reductions, and regenerates vector figures and TeX tables in `build/report/generated/`. `inputs.json` pairs their hashes with the study inputs. Output PDF replacement occurs only after a successful compile and layout checks; a failed rebuild does not replace a previous copy. `--figures-only` exercises the data and graphics path without TeX.

To regenerate the input results, first acquire the observation and forcing assets as documented in [`../data/README.md`](../data/README.md) and [`../scripts/ERA5.md`](../scripts/ERA5.md), then run:

```sh
python -m floecast.experiment
python -m floecast.uncertainty
python -m floecast.satellite         # supply --offline for an existing complete cache
python scripts/build_report.py
```

`python -m pytest -q reports/test_report_build.py` checks missing-input rejection, prevents fixture promotion, and exercises the generator on explicitly synthetic values. A separately requested `--fixture` compilation writes only a watermarked PDF under the isolated build directory, never the reading copy. No private documents are required by any report command.

Evidence map:

| Product | Source |
|---|---|
| GPS QC table | `data/processed/observations_qc.json` |
| Cohort, fit and held-out performance | `results/run.json`, `cases.csv`, `paired.csv`, `metrics.csv`, `bootstrap.csv` |
| Conditional scores and selected path examples | `results/regimes.csv`, `trajectories.csv`, `run.json` |
| Satellite-support re-stratification | `results/satellite_icebird_{windows,metrics}.csv`, `satellite_icebird_manifest.json` |
| Radial enclosure, sensitivity | `results/uncertainty/` per-case and grouped diagnostics |
| Convergence, stress test | Fresh controlled executions of `floecast.models.simulate`, not hindcast fits |
