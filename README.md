# Evaluating task completion over time

A detector can fire before a task is complete and still find the next interval of success. This evaluator measures the first declaration, subsequent detections and the duration of incorrect indications on the same clock. It uses recorded scores and a binary task reference.

## Running the analysis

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
