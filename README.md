# qPyCR

[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/sdmoore-labs/qPyCR/HEAD?labpath=notebooks%2FqPyCR_v_current.ipynb)

qPyCR is a notebook‑first qPCR analysis workflow that implements global data fitting using a recursive PCR model.  
It accepts raw, unadjusted CSV (.csv), RDES (.tsv), and RDML (.rdml) inputs (not platform-corrected) and reports max/KD (performance), Cq, and Seed for each sample.

### Example Outputs

<p align="center">
  <img src="https://raw.githubusercontent.com/sdmoore-labs/qPyCR/main/images/Readme_Output.png" alt="Output csv viewed in spreadsheet" width="500">
</p>

<br>

<p align="center">
  <img src="https://raw.githubusercontent.com/sdmoore-labs/qPyCR/main/images/Cq_Threshold_2.png" alt="Cq analysis plot" width="48%" style="display:inline-block;">
  <img src="https://raw.githubusercontent.com/sdmoore-labs/qPyCR/main/images/Global_Fitting_2.png" alt="Global fitting plot" width="48%" style="display:inline-block;">
</p>


## Recommended Use

This project is designed to run as a Jupyter notebook. Choose one:

**Option 1: Binder (no install)**  
Click the badge above to launch the notebook in your browser — no setup required.  
Use `../examples/test_data.csv` as the input path. Outputs are saved to `notebooks/outputs/` — download before closing the session.

**Option 2: Google Colab**  
Upload the notebook from `notebooks/` to [Google Colab](https://colab.research.google.com/).

**Option 3: Local Jupyter**  
Clone the repo and run `pip install -r requirements.txt`, then open the notebook in `notebooks/`.

### Running the Analysis

1. Run cells in order (Cell‑0 → Cell‑11).
2. Use `-e` for evaluation outputs or `-d` for full debug outputs.
3. In some environments, 'Run All' may hang after providing input selections; you can click 'Run' repeatedly to step through the remaining cells.



## Changelog

### v1.4.0 — Improved Baseline Adjustment

- Cell‑3 / package baseline: exponential fit first (unchanged), then a new baseline‑window Theil‑Sen tilt (`window_tilt` / `window_shift`) with `rawmed` end rule, leading trim, and mean‑centered intercept; previous dynamic‑linear fallback retained when no window is found.
- Defaults: `APPLY_BASELINE_TILT=True`, `USE_BASELINE_WINDOW=True`; plots use integer cycle ticks only.
- **Pip note:** pushing this release to GitHub does not update installs from PyPI. Pip users get v1.4.0 only after a published package release (`pip install -U qpycr`).

## Alternative: Local Install via pip

For command-line use without a notebook environment. The package runs the same Cells 2–11 as the notebook and accepts CSV, RDES (.tsv), and RDML (.rdml) files:

```bash
pip install qpycr
```

**Run analysis from the command line:**

```bash
qpycr your_data.csv              # Basic analysis
qpycr your_data.csv -e           # With evaluation outputs
qpycr your_data.csv -d           # With debug outputs
qpycr your_data.csv -o results/  # Custom output directory
qpycr your_data.csv --no-baseline  # Skip baseline adjustment
qpycr your_data.rdml -e          # RDML input (or .tsv for RDES)
```

**Or use in Python scripts:**

```python
from qpycr import analyze
results = analyze("your_data.csv")
```

Results are saved to the `outputs/` folder (or your specified directory).

## Inputs

Supported formats:
- **CSV**: `Cycle` column + sample columns with fluorescence data for each cycle
- **RDES (.tsv)**: Real-time PCR Data Essential Spreadsheet format (tab-separated)
- **RDML (.rdml)**: Real-time PCR Data Markup Language (XML/ZIP format)

## Outputs

Cell‑11 generates the final report:

- `*--qPyCR_Analysis_Outputs--*.csv`
- Columns: `Sample`, `Target`, `Amplification_Status`, `Max_KD_Ratio`, `Cq`, `Seed`

Evaluation/Debug modes add intermediate CSVs and plots in `outputs/`. When the input includes Target names, multi-sample plots are colored by Target.

## Folder Structure

```
qPyCR/
├── notebooks/      # Jupyter notebooks (run these)
├── cells/          # Individual cell scripts (for inspection/modification)
├── qpycr/          # Python package and command-line interface (runs cells/)
├── examples/       # Example datasets
├── images/         # Images for Readme
└── requirements.txt
```



## Scientific Background

This software implements and extends the use of the recursive PCR model described in:

> Carr AC, Moore SD (2012) Robust quantification of polymerase chain reactions using global fitting.  
> PLoS ONE 7(5): e37640. [https://doi.org/10.1371/journal.pone.0037640](https://doi.org/10.1371/journal.pone.0037640)

Is also generates the max/KD ratio for reaction performance evaluation described in:

> Moore SD (2025) Thermal-bias PCR: generation of amplicon libraries without degenerate primer interference.
> Peer J. Oct 24:13:e20241. [https://doi.org/10.7717/peerj.20241](https://doi.org/10.7717/peerj.20241)



## Citation

If you use this software, please cite:

> Moore SD (2026) qPyCR: A qPCR Data Analyzer for Template Quantification and the Detection of Performance Outliers.
> bioRxiv. [https://www.biorxiv.org/content/10.64898/2026.10.08.757329v1](https://www.biorxiv.org/content/10.64898/2026.10.08.757329v1)

You may also cite this repository:

- qPyCR (repository): [https://github.com/sdmoore-labs/qpycr](https://github.com/sdmoore-labs/qpycr)

## License

MIT (see `LICENSE`).