# SerProt_DMS_EnzymaticAssay — kinetics analysis (`kinetics_tk`)

Michaelis-Menten analysis of plate-reader kinetics (variants in rows, two substrates in columns 1-6 and 7-12).
Run every command from the project folder.

## 1. Install the dependencies (uv)

```bash
curl -LsSf https://astral.sh/uv/install.sh | sh   # once, if uv is not installed
uv sync                                            # creates .venv and installs kinetics_tk and its dependencies
```

Then run the scripts with `uv run python <script>` (or `.venv/bin/python <script>`).

## 2. Prepare the raw files (Qt scripts, in `scripts/`)

1. **Excel -> JSON.** Open the plate-reader Excel file (kept in `data/raw/`), select the kinetic table,
   name the wells and save a JSON, e.g. `data/interim/Replicate1.json`:

   ```bash
   uv run python scripts/plate_assay_extract.py [file.xlsx]
   ```

2. **Select the fit interval of each well.** Choose the input JSON (`Replicate1.json`) and the output JSON
   (`Replicate1_updated.json`), then drag the interval to fit on each trace. Re-opening an existing output
   file lets you resume:

   ```bash
   uv run python scripts/select_intervals.py
   ```

Repeat for each replicate. The result is `data/interim/Replicate<N>_updated.json`.

## 3. Run the analysis (numbered scripts)

| Script | What it does | Output |
|---|---|---|
| `01_plot_kinetic_fits.py` | linear fit of each well's interval (initial slope); writes the slopes into the JSON | `results/kinetic_fits.pdf` |
| `02_fit_michaelis_menten.py` | Michaelis-Menten fit (Vmax, Km, Vmax/Km) of each variant on each substrate | `results/michaelis_menten_fits.pdf` |
| `03_average_replicates.py` | AAPR/AAPK ratio of Vmax/Km in each replicate, weighted average over the replicates, z-test of every variant against Tr (alpha = 0.01) | `results/vmax_km_ratio_average.pdf` |
| `03a_average_replicates_without_5mM.py` | same as 03, but **self-contained and only a test**: it leaves out the 5 mM point (the highest concentration) from the fits, to check whether including it changes the results | `results/analysis_no5mM.pdf` |

Run them in order, one replicate at a time for 01 and 02, all replicates together for 03 and 03a:

```bash
uv run python 01_plot_kinetic_fits.py data/interim/Replicate1_updated.json --output-pdf results/kinetic_fits_1.pdf
uv run python 02_fit_michaelis_menten.py data/interim/Replicate1_updated.json --output-pdf results/michaelis_menten_fits_1.pdf
uv run python 03_average_replicates.py data/interim/Replicate{1,2,3}_updated.json
uv run python 03a_average_replicates_without_5mM.py data/interim/Replicate{1,2,3}_updated.json
```

Or do 01-03 for replicates 1, 2 and 3 in one go:

```bash
scripts/run_all_replicates.sh            # or e.g. scripts/run_all_replicates.sh 3
```

Every script prints what it does step by step; `--help` lists the options (variants, concentrations,
substrate columns, reference variant, alpha, output PDF, ...).
Note that `01_plot_kinetic_fits.py` adds the fits to the input JSON (use `--output-json` to write elsewhere).
