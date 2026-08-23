# Ferroptosis TNBC

## Project mission

This repository replaces inherited, non-reproducible breast-cancer analysis code with an understandable and reproducible modern reanalysis.

The work has three goals:

1. Establish what the code in `legacy/` does, which inputs and hidden objects it expects, and the order in which it was probably run.
2. Reimplement the recoverable analyses as readable Quarto notebooks backed by testable R functions.
3. Provide a one-command `targets` workflow that regenerates the derived data, statistical results, figures, and reports.

Implementation scope is limited to analyses represented in the five scripts under `legacy/`. The manuscript in `references/ferroptoza rad.pdf` is a comparison source. Do not invent implementations for manuscript-only analyses.

This is a modern reanalysis, not an exact preservation of questionable legacy choices. Scientifically justified results may differ from the manuscript. Never tune an analysis merely to make its outputs resemble the manuscript.

## Sources of truth and evidence

- Treat `legacy/` as read-only historical evidence. Never edit, format, rename, or delete its contents.
- Treat the reference manuscript as a record of claimed methods and findings, not as proof that a computation was performed as described.
- Treat the rebuilt pipeline, its recorded inputs, and its generated artifacts as the authoritative reproducible implementation once they exist.
- Do not claim that a result was replicated merely because a plot looks similar. Distinguish:
  - reconstruction of the original code path;
  - numerical reproduction of an output;
  - agreement with a scientific conclusion.
- Label reconstruction claims consistently:
  - `Observed`: directly supported by repository code, data, or metadata.
  - `Claimed`: stated in the manuscript.
  - `Inferred`: plausible but not directly supported; include the evidence and uncertainty.
  - `Modernized`: intentionally changed from the legacy approach; explain why.
  - `Blocked`: cannot be established from available evidence; state what is missing.
- Never silently convert an inference into a fact. If evidence conflicts, record the conflict.

## Required working sequence

Before rebuilding an analysis, create or update a reconstruction map that records:

- the scientific question and cohort;
- the relevant legacy script and manuscript section;
- likely execution order;
- required packages and external datasets;
- file inputs and outputs;
- objects assumed to exist in the interactive R session;
- hard-coded paths, missing inputs, and other blockers;
- important statistical choices and suspected defects;
- the evidence label for each conclusion.

Work in this order:

1. Inventory and trace the legacy workflow without changing it.
2. Define explicit data and artifact contracts.
3. Implement small R functions with checks at their boundaries.
4. Connect the functions through `targets`.
5. Build Quarto notebooks that explain and consume pipeline artifacts.
6. Compare modern outputs with documented legacy and manuscript claims.
7. Run focused tests, then the complete feasible pipeline.

Do not combine archaeology and modernization silently. First describe the legacy behavior, then identify the modern replacement and rationale.

## Reproducible project architecture

- Use `renv` to record R package versions.
- Use `targets` to encode dependencies, execution order, caching, and the complete analysis graph.
- The primary execution interface is:

  ```sh
  Rscript -e 'targets::tar_make()'
  ```

- Quarto reports are downstream products of the pipeline. A notebook must read declared inputs or target artifacts and must not depend on objects left in an interactive session.
- Put reusable computation in R functions rather than large notebook cells. Keep notebooks focused on questions, interpretation, diagnostics, and limitations.
- Use repository-relative paths. Do not use `setwd()`, absolute user paths, or assumptions about the directory from which an individual script is sourced.
- Do not rely on `.RData`, `.Rhistory`, or manually created global objects.
- Do not install packages inside analysis scripts or notebooks. Declare dependencies through the project setup and report missing packages clearly.
- Keep raw data immutable and out of Git. Derived artifacts must be reproducible from declared raw inputs.
- Write generated data, fitted models, tables, figures, and rendered reports only to documented output directories. Do not scatter outputs in the repository root.
- Do not overwrite a source artifact with a transformed version.
- Prefer explicit function arguments and return values over global variables or side effects.
- Fail early with useful messages when an input, column, gene identifier, package, or artifact is missing.

## Data acquisition and provenance

Maintain a data manifest for every external dataset. Record, when available:

- cohort name and accession;
- authoritative source and retrieval method;
- release or retrieval date;
- file names, versions, and checksums;
- expected cache location;
- approximate download and extracted size;
- license or access restrictions;
- code responsible for retrieval and validation.

Public inputs may be downloaded into an ignored raw-data cache, but ask the user before the first large download. Do not repeatedly download an input that is already cached and validated. Never commit raw patient-level or controlled-access data. Do not expose credentials, tokens, or sensitive metadata in code, logs, reports, or Git.

If a required input is unavailable, document it as `Blocked`. Do not fabricate a substitute or quietly switch cohorts.

## Scientific and statistical guardrails

At each dataset boundary, verify and report:

- sample and patient identifiers, uniqueness, and ordering;
- expression-matrix dimensions and orientation;
- alignment between expression and clinical records;
- gene identifier type, mapping success, and duplicate handling;
- cohort inclusion and exclusion counts;
- missing clinical and survival values;
- survival time units and event coding;
- normalization and transformation state.

Additional requirements:

- Make subtype definitions, exclusion criteria, transformations, duplicate-gene rules, statistical thresholds, and multiple-testing corrections explicit.
- Set and record deterministic seeds for cross-validation, t-SNE, UMAP, resampling, and other stochastic procedures.
- Separate exploratory from confirmatory analysis and label it in reports.
- Fit preprocessing choices, feature selection, model coefficients, coefficient direction, and risk thresholds using the training cohort only.
- Carry the frozen model and prespecified threshold into external validation. Do not optimize a new validation-cohort cutoff and describe it as independent validation.
- Report effect sizes, uncertainty, sample counts, and adjusted p-values where appropriate; do not report significance alone.
- Include appropriate diagnostics and sensitivity analyses for consequential modeling assumptions.
- Treat suspicious legacy behavior as an investigation finding, not a requirement to preserve. Known examples that require explicit checking include sample-order assumptions, inconsistent risk-score signs, survival day/month confusion, duplicated gene symbols, and cohort-specific cutoff optimization.
- If a modern method changes a legacy result, retain the modern result and explain the discrepancy. Do not selectively change methods after seeing the desired outcome.

## Quarto notebook requirements

Each analysis notebook must state:

- the scientific question;
- cohort and declared inputs;
- method and important assumptions;
- quality-control and validation checks;
- results with interpretable figures and tables;
- differences from legacy behavior;
- limitations and unresolved questions;
- the target artifacts it consumes and produces.

Notebooks must render from a clean session. Avoid hidden state, unexplained magic numbers, enormous unannotated code cells, and manual steps required only to obtain the published output.

## Testing and acceptance

- Add focused tests for reusable functions and high-risk data transformations.
- Include assertions for identifiers, dimensions, ordering, expected columns, valid factor levels, survival coding, non-finite values, and model feature compatibility.
- Use small fixtures or sampled data for fast tests; do not require full cohort downloads for every unit test.
- Test deterministic behavior when a seed is specified.
- Verify that external validation uses the frozen training specification.
- Render notebooks in clean sessions as part of the pipeline when dependencies and data are available.
- Before declaring an analysis complete, run its affected targets and tests. Run the full feasible pipeline for changes that affect shared preprocessing or model artifacts.
- If a test cannot run because data, software, network access, or compute is unavailable, state exactly what was and was not verified.

An analysis is complete only when its inputs are traceable, execution is non-interactive, outputs are declared, checks pass, methodological deviations are documented, and a reader can understand the result without reading the legacy script.

## Visible multi-agent collaboration

Use subagents when a task divides into bounded, independent investigations, for example:

- tracing one legacy workflow;
- comparing a defined manuscript section with code;
- auditing a statistical assumption;
- reviewing data provenance or reproducibility;
- checking a completed implementation without editing it.

Do not delegate merely to appear busy, and do not assign overlapping edits to multiple agents.

Before delegation, tell the user:

- the question assigned to the subagent;
- why it can be investigated independently;
- its allowed scope;
- the artifact or answer expected.

After delegation, the lead agent must:

- inspect the subagent's evidence;
- verify important claims against the repository or primary sources;
- reconcile disagreements explicitly;
- summarize what was found, what was independently confirmed, and what remains uncertain.

Subagents provide evidence and review. The lead agent retains responsibility for scientific interpretation, architecture, integration, and the final answer. Decisions that materially change scientific scope or methodology remain with the user.

When the user is learning the workflow, briefly explain why a task was or was not delegated and how the result was checked. Keep these explanations practical and tied to the current task.

## Change discipline

- Preserve unrelated user changes in a dirty worktree.
- Keep changes small and reviewable. Do not mix broad refactoring with a scientific-method change unless the dependency is unavoidable.
- Document intentional changes to public artifact names, schemas, model specifications, or target names.
- Do not delete data or generated results unless the exact scope is understood and the user has authorized it.
- Do not present generated or inferred values as observed data.
- Summarize changed files, verification performed, remaining blockers, and the next reproducible command in every implementation handoff.
