# Robot completion evaluation

The unit of decision is the first positive declaration on a trial. A later hit may occur on that same trial. The numerical reconstruction keeps both outcomes and compares a simulated hold against continuation at a shared trigger.

## CPU reproduction

Version 1.0.0. The standalone evaluator works with your own trial, query and rule files. To reproduce the supplied study estimates, unpack numeric-v1.0.0.zip alongside the code. Name the checkout GitHub or adjust the commands below. Download the [version 1.0.0 trial data](https://doi.org/10.5281/zenodo.25144636) from Zenodo. The 38 MB numeric ZIP is sufficient for the commands below. The motion ZIP contains optional simulation records. Use a fresh Python 3.13.5 environment and run the following from the directory containing GitHub and numeric.

    python -m pip install -r GitHub/requirements.txt
    python -B -m unittest discover -s GitHub
    python -B GitHub/reproduce.py numeric output

The output directory must be new. After dependencies are installed the calculation runs offline. It validates the data manifest, reconstructs the original Tables 2–4, exports the underlying data of Figures 3–15, checks reference alignment and computes the matched estimates. Compare output/estimates.json with expected.json. FVN counts false, valid and absent declarations in that order. The two hold effects use different trigger populations.

See numeric/README.md, fields.csv, table_map.csv and panel_map.csv. The optional motion archive is separate. Numerical reconstruction uses stored scores. Original image rendering and model inference require upstream resources outside this repository.

## Other traces

The standalone evaluator accepts three CSV files in a directory. Run python GitHub/evaluate.py --help for the arguments. The tests illustrate comparison, persistence, response and censoring. Keep each trial separate when summarizing outcomes.

## Standalone evaluator

Use Python 3.10 or later. The implementation uses the standard library. Put the three CSV files below in one input directory and choose a new directory for the results.

```shell
python evaluate.py input output
python evaluate.py input prefixes --horizons 1 2
python -m unittest test_evaluate
```

The first command evaluates each stream through its last reference sample. The second evaluates two prefixes in seconds. Use horizons that coincide with reference samples in every trial. A prefix includes queries at its endpoint. The tests use synthetic sequences.

## Input files

All CSV files use UTF-8 and a header row. Supply complete scored streams. A missing query row is indistinguishable from an unscheduled query. Check schedule completeness against the collection protocol before running.

| File | Columns in order |
| --- | --- |
| `reference.csv` | `trial,tick,seconds,positive` |
| `queries.csv` | `cohort,task,trial,scorer,schedule,tick,score` |
| `rules.csv` | `cohort,scorer,rule,comparison,cutoff,beta,run_length` |

Give each trial a globally unique identifier. Its reference ticks start at zero and increase by one. Seconds increase strictly. Set positive to 0 or 1. Each query points to an exact reference tick and carries a finite score. Order queries by increasing tick within each stream. If a stream has no scheduled queries, include its identifiers once with both tick and score empty. A trial with no stream identifiers raises an error. To compare schedules, give each one a distinct label and its own sequence of scores.

Rules apply to all streams with the matching cohort and scorer. Set comparison to `gt` for strict threshold crossing or `eq` for an exact grade. A nonzero beta gives the weight of the previous smoothed value. The first observed score initializes the smoother. The run length counts consecutive qualifying queries, including the current one.

A baseline threshold and a second fixed threshold differ in cutoff. Persistence changes the run length. A combined rule changes both. Exponential smoothing uses a beta between zero and one, excluding one. For a threshold estimated on separate calibration trials, supply that cutoff as a fixed input. The evaluator does not estimate it or certify a risk bound.

## Interpreting the results

`trials.csv` records the first declaration as valid (V), false (F) or absent (N). A prefix before the first query is marked `no_query`. Valid delay starts at the first positive reference sample. The query false-positive fraction uses negative-reference queries as its denominator.

Each decision holds until the next query. Time before the first query is unknown. The last reference sample contributes no duration. False exposure measures the fraction of known negative time with a high indication. Low exposure measures the fraction of known positive time with a low indication. A complete window has both an observed entry and an observed exit. A hit requires a new high query from entry inclusive to exit exclusive.

`summary.csv` groups trials by cohort, task, scorer, schedule, rule and horizon. Horizon labels are rounded to nanoseconds to group clocks with floating-point drift. The false fraction covers all trials. Valid detection divides valid declarations by trials that reached the target. The primary gap, `gap_pp`, subtracts the mean trial-level query false-positive fraction from the overall false fraction and multiplies by 100. Trials without negative queries contribute to the overall false fraction but have no defined query false-positive fraction. The companion `common_gap_pp` restricts both terms to trials with negative queries. Empty numeric fields indicate undefined quantities.

## Terms

The MIT licence applies to this code. See NOTICE.md for dependencies. No model files, image assets or recordings are included.
