# BICS Paper 1: additional reproduction files

This package contains the one-command wrapper, the two sensitivity-analysis
scripts, and the corresponding reference JSON outputs. It supplements the
original public analysis code, which is pinned at
[509ad935b5ed0b6428d828432a6caa22c37ac66b](https://github.com/TaylorResearchLab/biological-information-limit-1/tree/509ad935b5ed0b6428d828432a6caa22c37ac66b).

Use the pinned analysis checkout's documented Python environment, including
its pinned numerical dependencies. From the extracted companion package:

```sh
bash tools/reproduce_paper.sh /path/to/analysis-checkout /path/to/new-output-directory
```

The output directory must not already exist. The wrapper downloads the eLife
source supplement and verifies the nested source archive. Alternatively,
supply the nested archive as the optional third argument. It verifies the
analysis sources, compares nine regenerated derived files byte for byte,
and compares both new outputs with the JSON references in this package.
The original individual reproduction commands run in the analysis checkout.
