# Longitudinal TCR Change-Point Detection

Coursework repository for Group 9's BMI3 ICA project. We are developing a simple temporal segmentation method for identifying changes in T-cell receptor (TCR) clonotype relative abundance across repeated samples.

## Team Context

The input is clonotype count tables with sampling times, subject identifiers, and total sampling depths. A clonotype is defined within a subject using its exact CDR3 nucleotide sequence and consistent V and J gene annotations.

For each clone, the algorithm treats the observed trajectory as a sequence of relatively stable frequency intervals. It uses a binomial likelihood to score candidate segments, dynamic programming to select a low-cost segmentation, and backtracking to recover change points. The output should report clone trajectories, estimated change points, change magnitudes, and statistical support.

This is a coursework research prototype. Keep the main algorithm clear and directly implementable; do not add production-style abstraction or defensive machinery unless it protects a stated assumption or affects scientific interpretation.

## Current Method Decisions

- A segment represents an interval with one clone frequency.
- A binomial likelihood provides the segment score.
- A penalty $\lambda$ discourages unnecessary segments.
- The cost function and fixed-$\lambda$ strategy are initial choices, not claims of an optimal model. We will assess alternatives with simulated and real data.
- Results describe changes in clone proportions, not absolute cell counts, treatment causation, or antigen specificity.
- A zero count is a possible sampling outcome, not proof that a clone disappeared.

## Repository Layout

    00_proposal/       Proposal sources: editable LaTeX and original Word drafts
    01_project/        Core implementation
    02_note/           Design notes, meeting records, experiments, and handouts
    03_figures/        Final figures for the proposal, report, and presentation

The current proposal source is 00_proposal/latex/main_algorithm.tex. The Word drafts are retained as source material and should not be edited when working on the LaTeX proposal. Course handouts are in 02_note/handout/.

## Run and plot detected change points

From `01_project/src/` in Python:

```python
from pipeline import run_pipeline
from plot import plot_trajectory

results = run_pipeline("../data/real data/real data", penalty=1, penalty_mode="linear")
figure = plot_trajectory(results, output="top_change_points.png")
```

Pass `output="change_points.csv"` to `run_pipeline` to also export the change-point table.
The plot selects clones from the five change points with the largest absolute
log2 fold change among those with a Fisher-based BH-adjusted p-value at or below
0.05. Each selected clone gets one panel showing all its change points.
Change points with an undefined fold change are omitted from the ranking.

## Planned Work Areas

- Simulation: generate trajectories with known change points, sampling depths, and compositional effects.
- Segmentation: implement segment scoring, dynamic-programming recurrence, and backtracking.
- Baselines: implement fold-change thresholds and pairwise binomial comparisons.
- Benchmarking: compare runtime, precision, recall, F1 score, false-positive rate, and change-point distance.
- Real data: prepare the CTMS1 dataset (GSE222011) for the common input format.

For small time series, brute-force enumeration will verify that dynamic programming finds the same optimum. It is a correctness check, not the biological baseline. Different cost functions and $\lambda$ strategies are sensitivity analyses; fold-change and pairwise methods are the baselines.

## Working Agreement

Make focused changes and keep the pipeline runnable at each step. Do not commit raw data, generated LaTeX files (.aux, .log, .out, .fls, .fdb_latexmk, .synctex.gz), or temporary outputs. Before changing shared interfaces, record the proposed input and output shape in the relevant module or discuss it with the group.
