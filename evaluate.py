"""Evaluate completion declarations against a sampled task reference."""
import argparse
from collections import defaultdict
import csv
from math import fsum, isfinite
from pathlib import Path
from statistics import fmean


def decisions(scores, rule):
    """Apply a causal smoother, a comparison, then a consecutive-positive gate."""
    cutoff = float(rule["cutoff"])
    beta = float(rule["beta"])
    count = int(rule["run_length"])
    comparison = rule["comparison"]
    if not (isfinite(cutoff) and 0 <= beta < 1 and count > 0 and comparison in {"gt", "eq"}):
        raise ValueError(f"Invalid decision rule: {rule}")
    streak = 0
    previous = None
    for value in scores:
        if not isfinite(value):
            raise ValueError("A scheduled score is missing or non-finite")
        filtered = value if previous is None else beta * previous + (1 - beta) * value
        previous = filtered
        high = filtered > cutoff if comparison == "gt" else filtered == cutoff
        streak = streak + 1 if high else 0
        yield streak >= count


def ratio(a, b):
    return a / b if b else None


def evaluate(times, reference, queries, rule):
    """Ticks index reference samples. Intervals inherit the value at their left end."""
    ticks = list(queries)
    if ticks != sorted(ticks) or any(i < 0 or i >= len(times) for i in ticks):
        raise ValueError("Queries must use increasing ticks on the reference grid")
    high = dict(zip(ticks, decisions(queries.values(), rule), strict=True))
    first = next((i for i in ticks if high[i]), None)
    entry = next((i for i, y in enumerate(reference) if y), None)
    outcome = "N" if high else "no_query"
    if first is not None:
        outcome = "V" if reference[first] else "F"

    negatives = [i for i in ticks if not reference[i]]
    false_queries = sum(high[i] for i in negatives)
    known_negative, false_time = [], []
    known_positive, low_time = [], []
    held = None
    windows = hits = 0
    # A window already open at the start has an unobserved entry.
    open_window = False
    detected = False
    for i, positive in enumerate(reference):
        if i and positive != reference[i - 1]:
            if positive:
                open_window = True
                detected = False
            elif open_window:
                windows += 1
                hits += int(detected)
                open_window = False
        if i in high:
            held = high[i]
            if open_window and held:
                detected = True
        if held is None or i + 1 == len(times):
            continue
        duration = times[i + 1] - times[i]
        if positive:
            known_positive.append(duration)
            if not held:
                low_time.append(duration)
        else:
            known_negative.append(duration)
            if held:
                false_time.append(duration)

    return dict(outcome=outcome, first_tick=first,
                first_s=times[first] if first is not None else None,
                entry_s=times[entry] if entry is not None else None,
                valid_delay_s=times[first] - times[entry] if outcome == "V" else None,
                queries=len(high), negative_queries=len(negatives), false_queries=false_queries,
                query_fpr=ratio(false_queries, len(negatives)),
                known_negative_s=fsum(known_negative), false_high_s=fsum(false_time),
                false_exposure=ratio(fsum(false_time), fsum(known_negative)),
                low_exposure=ratio(fsum(low_time), fsum(known_positive)),
                windows=windows, hits=hits)


def summarize(rows):
    eligible = [r for r in rows if r["outcome"] != "no_query"]
    common = [r for r in eligible if r["query_fpr"] is not None]
    false = sum(r["outcome"] == "F" for r in eligible)
    valid = sum(r["outcome"] == "V" for r in eligible)
    attained = sum(r["entry_s"] is not None for r in rows)
    gap = [int(r["outcome"] == "F") - r["query_fpr"] for r in common]
    false_fraction = ratio(false, len(rows))
    mean_fpr = fmean(r["query_fpr"] for r in common) if common else None
    return dict(trials=len(rows), no_query=len(rows)-len(eligible), false=false,
                valid=valid, silent=len(eligible)-false-valid,
                false_fraction=false_fraction, valid_detection=ratio(valid, attained),
                common_trials=len(common),
                mean_query_fpr=mean_fpr,
                gap_pp=100 * (false_fraction - mean_fpr) if common else None,
                common_gap_pp=100 * fmean(gap) if gap else None,
                complete_windows=sum(r["windows"] for r in rows),
                window_hits=sum(r["hits"] for r in rows))


def read(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        yield from csv.DictReader(f)


def save(path, rows):
    with path.open("x", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def run(data, output, horizons):
    clocks = defaultdict(list)
    labels = defaultdict(list)
    for r in read(data / "reference.csv"):
        trial = r["trial"]
        t = float(r["seconds"])
        ts = clocks[trial]
        if int(r["tick"]) != len(ts) or not isfinite(t) or (ts and t <= ts[-1]):
            raise ValueError(f"Invalid reference grid for {trial}")
        if r["positive"] not in ("0", "1"):
            raise ValueError("Expected a binary reference")
        ts.append(t)
        labels[trial].append(r["positive"] == "1")

    streams = defaultdict(dict)
    for r in read(data / "queries.csv"):
        key = tuple(r[k] for k in ("cohort", "task", "trial", "scorer", "schedule"))
        if key[2] not in clocks:
            raise ValueError(f"Missing reference for {key}")
        q = streams[key]
        if r["tick"] == r["score"] == "":
            if q:
                raise ValueError(f"Conflicting empty stream for {key}")
            streams[key] = None
            continue
        if q is None:
            raise ValueError(f"Conflicting query for empty stream {key}")
        i = int(r["tick"])
        if i < 0 or i >= len(clocks[key[2]]) or (q and i <= next(reversed(q))):
            raise ValueError(f"Invalid query tick for {key}")
        q[i] = float(r["score"])
        if not isfinite(q[i]):
            raise ValueError(f"Invalid score for {key}")

    missing = set(clocks) - {k[2] for k in streams}
    if missing:
        raise ValueError(f"Missing stream identifiers for trials {sorted(missing)}")
    rules = defaultdict(dict)
    for r in read(data / "rules.csv"):
        group = rules[r["cohort"], r["scorer"]]
        if r["rule"] in group:
            raise ValueError("Duplicate rule")
        group[r["rule"]] = r

    rows = []
    groups = defaultdict(list)
    for (cohort, task, trial, scorer, schedule), q in streams.items():
        ts = clocks[trial]
        applicable = rules[cohort, scorer]
        if not applicable:
            raise ValueError(f"No rule for {cohort}, {scorer}")
        for horizon in horizons or [ts[-1]]:
            if not isfinite(horizon) or horizon < ts[0] or horizon > ts[-1] + 1e-9:
                raise ValueError("Horizon outside the reference clock")
            end = sum(t <= horizon + 1e-9 for t in ts)
            if abs(ts[end-1] - horizon) > 1e-9:
                raise ValueError("Horizon must coincide with a reference sample")
            prefix = {i: v for i, v in (q or {}).items() if i < end}
            for name, rule in applicable.items():
                result = evaluate(ts[:end], labels[trial][:end], prefix, rule)
                group = dict(cohort=cohort, task=task, scorer=scorer, schedule=schedule,
                             rule=name, horizon_s=round(horizon, 9))
                rows.append(dict(trial=trial, **group, **result))
                groups[tuple(group.items())].append(result)
    if not rows:
        raise ValueError("No scored streams")
    output.mkdir(parents=True, exist_ok=False)
    save(output / "trials.csv", rows)
    save(output / "summary.csv", [dict(**dict(g), **summarize(rs)) for g, rs in groups.items()])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--horizons", nargs="+", type=float)
    args = parser.parse_args()
    run(args.data, args.output, args.horizons)
