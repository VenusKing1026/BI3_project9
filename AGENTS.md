# Repository Guidelines

## Project Structure

This repository contains the material for a BMI3 ICA mini-project proposal and its implementation. The working manuscript is `00_proposal/latex/main_algorithm.tex`, an IEEEtran LaTeX document covering background literature, methodology, research plan, resources, and references. Its compiled deliverable is generated beside it.

Original Word drafts are in `00_proposal/docx/`. Course handouts are in `02_note/handout/`. Put code in `01_project/src/`, small checks in `01_project/tests/`, shared decisions in `02_note/`, and final figures in `03_figures/`.

## Build and Review Commands

Compile the proposal from its LaTeX directory with:

```powershell
Set-Location 00_proposal/latex
pdflatex main_algorithm.tex
```

Run it twice when cross-references or the table of contents change. If available, use `latexmk -pdf main_algorithm.tex` for an incremental build and automatic repeat passes. Open `main_algorithm.pdf` after every meaningful edit and confirm it meets the two-page limit stated in the template.

There is no automated test suite. Treat a successful, warning-free LaTeX compilation and visual PDF review as the required validation.

## Writing and LaTeX Style

Keep content direct, scientifically precise, and accessible to non-specialists. Define abbreviations on first use and avoid unexplained jargon. Preserve the existing IEEEtran structure and use semantic section commands (`\section`, `\subsection`) rather than manual visual formatting.

Indent wrapped LaTeX content by four spaces, retain one sentence per logical paragraph where practical, and use descriptive labels if adding cross-references (for example, `\label{sec:methodology}`). Cite sources consistently in the References section. Do not edit generated LaTeX files by hand.

## Scope and Simplicity

This is a coursework research prototype, not a production service. Keep the central pipeline visible: prepare clone counts, score candidate segments with the binomial model, run the dynamic-programming recurrence, and backtrack change points. Prefer short, transparent functions and straightforward data structures over framework layers, generic abstractions, or exhaustive validation paths. Add checks only when they protect a stated input assumption or make a result scientifically interpretable. Explain limitations plainly instead of using defensive prose to pre-empt every hypothetical failure.

## Contributions and Review

This directory is not currently a Git repository, so no local commit-message history or pull-request convention is available. When version control is introduced, use short imperative commits such as `Clarify segmentation penalty rationale`.

For each contribution, state the affected proposal section, summarize factual or methodological changes, identify new sources, and include the regenerated PDF for review. Reviewers should check scientific accuracy, alignment between Word drafts and the LaTeX manuscript, compilation success, and the final page count.
