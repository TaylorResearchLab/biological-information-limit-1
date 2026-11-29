# Reproducing the paper

## Setup

Use Python 3.13.5 and install `requirements.txt` in a virtual environment as described in the [README](../README.md#install-once). Run `python verify_sources.py` to check the source and data checksums.

## Tables and figures

```bash
python generate_artifacts.py --out runs/my_artifacts
```

This command runs all three examples. Results follow the same structure as [artifacts](../artifacts/). Each figure uses the newly calculated CSV values. The [Methods map](../METHODS_MAP.md) identifies the script, functions and output for each result.

Each example can also be run separately. Use `--out` to select a new or empty folder beneath `runs/` or an absolute path outside the repository. A repeated run requires a new folder name. Published results and source files are protected.

## Numerical checks

```bash
python -m unittest discover -s tests -v
```

Each example compares its numerical output with the corresponding published results. The Msn2 calculations include 272 primary comparisons and 544 linear programs. The full derived check reconstructs 1,360 comparisons across five response definitions.

```bash
python examples/03_msn2_reporters/run_msn2_reporters.py --full-derived --out runs/msn2_full
```

Exact fractions and discrete fields use exact comparison. Floating checks use the tolerances stated in the code. The information outputs retain certified numerical enclosures. These enclosures quantify numerical precision; the compatible-distribution ranges describe uncertainty about unmeasured relationships.

## Comparing your output

Open the CSV files and figure previews beside those in `artifacts/`. Checks also run automatically during calculation. A software test can compare a complete local bundle with the saved bundle:

```bash
BICS_REGENERATED_ARTIFACTS=runs/my_artifacts python -m unittest discover -s tests -p test_artifacts.py -v
```

Logs and environment records describe the individual run. Image bytes can vary across plotting libraries or fonts. `figure_data.json` supplies the exact values used for plotting.

## Source observations

[Data provenance](DATA_PROVENANCE.md) describes the source publications and the optional reconstruction from fluorescence trajectories. The primary artifact calculations use the files supplied in `data/`.

The independent source-window sensitivity analysis requires the separately downloaded Hansen and O'Shea fluorescence archive:

```bash
python tools/check_msn2_source_window.py \
    --archive /path/to/Supplementary_Source_Data.zip \
    --out provenance/msn2_source_window_sensitivity.json \
    --replace
```

The committed sensitivity record validates the primary reconstruction against repository references with an absolute tolerance of `1e-6`. A repeated run writes canonical JSON and can be compared byte for byte when the pinned environment is used.
### **Reproducing the response-model and stage-resolved comparisons**

From the analysis repository root, create a new output directory. Download the outer eLife supplement archive and verify the identity of the analyzed nested archive:

```sh
mkdir -p runs/paper1-review
curl -fL https://cdn.elifesciences.org/articles/06559/elife-06559-supp-v1.zip -o supplement.zip
unzip -p supplement.zip elife_poa_e06559_Supplementary_File_1.zip > source-data.zip
printf '%s  %s\n' a9be1b297d4945aae3b4d0c3d1734ac8ec4788da2e4bed8d43cd380e4783fd2b source-data.zip | sha256sum -c -
python tools/compare_msn2_response_models.py source-data.zip > runs/paper1-review/msn2-models.txt
python tools/msn2_resampling_check.py source-data.zip > runs/paper1-review/msn2-resampling.json
python tools/compare_ribosome_stage_information.py > runs/paper1-review/ribosome-stages.json
python tools/plot_ribosome_figure9c.py --manuscript-style --outdir runs/paper1-review
python tools/plot_msn2_figure4.py --output runs/paper1-review/figure_4.png
python tools/plot_tcr_figure7.py runs/paper1-review/figure_7.png
```

The model comparison reports condition-withholding log losses and the focal contrast. The resampling program reports the compatible endpoints, paired value, within-draw information differences and model-score contrasts using 2,000 draws with seed 20261129 by default. The ribosome program uses the UUC initiation-complex rates and acceptance ranges specified above. It reports initial-only, final-only and incremental information, and the endpoint-equivalent witnesses. The Figure 9C renderer uses those same calculations. The stage JSON key `rpsD` refers to the rpsD12 preparation. Figure 4 uses the checked CSVs underlying Tables 1 and 2; Figure 7 plots the T cell reference calculation at all eight depths.
