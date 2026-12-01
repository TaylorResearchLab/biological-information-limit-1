#!/usr/bin/env bash
# Run from the companion package against the pinned analysis repository.
set -euo pipefail
[ "$#" -ge 2 ] && [ "$#" -le 3 ] || {
  echo "usage: $0 ANALYSIS_CHECKOUT NEW_OUTPUT_DIRECTORY [NESTED_SOURCE_ZIP]" >&2; exit 2;
}
tools_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
analysis="$(cd -- "$1" && pwd)"
test ! -e "$2"
mkdir -p -- "$2"
out="$(cd -- "$2" && pwd)"
archive="$out/source-data.zip"
if [ "$#" -eq 3 ]; then
  cp -- "$3" "$archive"
else
  curl -fL https://cdn.elifesciences.org/articles/06559/elife-06559-supp-v1.zip -o "$out/supplement.zip"
  unzip -p "$out/supplement.zip" elife_poa_e06559_Supplementary_File_1.zip > "$archive"
fi
printf '%s  %s\n' a9be1b297d4945aae3b4d0c3d1734ac8ec4788da2e4bed8d43cd380e4783fd2b "$archive" | shasum -a 256 -c -
cd "$analysis"
# Exact Git revision for a checkout, with a byte-verified archive alternative.
if [ -e .git ]; then
  test "$(git rev-parse HEAD)" = 509ad935b5ed0b6428d828432a6caa22c37ac66b
fi
printf '%s  %s\n' d802dc8c531e5b03e4dc8b514dd2fa506b8cad71910e54900f0439310fb89a85 provenance/source_manifest.json | shasum -a 256 -c -
python verify_sources.py > "$out/source-verification.json"
python examples/03_msn2_reporters/run_msn2_reporters.py --out "$out/msn2_primary" --full-derived --skip-figures
python examples/01_tcell_proofreading/run_tcell_proofreading.py --out "$out/tcell" --skip-figures
python examples/02_ribosome_selection/run_ribosome_selection.py --out "$out/ribosome" --skip-figures
python tools/process_msn2_fluorescence.py --archive "$archive" --out "$out/msn2_derived"
for file in cell_features.csv.gz thresholds.json condition_counts.json pair_results.json reference_contrasts.json summary.json constraint_reveal.json member_provenance.json zero_audit.json; do
  cmp -- "data/msn2/$file" "$out/msn2_derived/$file"
done
python tools/compare_msn2_response_models.py "$archive" > "$out/msn2-models.txt"
python tools/msn2_resampling_check.py "$archive" > "$out/msn2-resampling.json"
python tools/compare_ribosome_stage_information.py > "$out/ribosome-stages.json"
python tools/plot_ribosome_figure9c.py --manuscript-style --outdir "$out"
python tools/plot_msn2_figure4.py --output "$out/figure_4.png"
python tools/plot_tcr_figure7.py "$out/figure_7.png"
python "$tools_dir/msn2_threshold_sensitivity.py" "$archive" > "$out/msn2-threshold-sensitivity.json"
python "$tools_dir/proofreading_sensitivity.py" > "$out/proofreading-sensitivity.json"
for file in msn2-threshold-sensitivity.json proofreading-sensitivity.json; do
  cmp -- "$tools_dir/../provenance/$file" "$out/$file"
done
printf '%s\n' 'Both sensitivity outputs match the saved references.'
