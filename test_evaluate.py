import unittest
import csv
from pathlib import Path
from tempfile import TemporaryDirectory
from evaluate import decisions, evaluate, summarize, run


def rule(cutoff=0.5, run_length=1, beta=0.0, comparison="gt"):
    return dict(cutoff=cutoff, run_length=run_length, beta=beta, comparison=comparison)


class CompletionTest(unittest.TestCase):
    def test_threshold_and_persistence(self):
        scores = [0.5, 0.7, 0.9, 0.2]
        self.assertEqual(list(decisions(scores, rule(run_length=2))), [False, False, True, False])
        self.assertEqual(list(decisions(scores, rule(0.8, 2))), [False] * 4)
        self.assertEqual(list(decisions([0, 1, 1], rule(beta=0.5))), [False, False, True])
        self.assertEqual(list(decisions([2, 3], rule(2, comparison="eq"))), [True, False])

    def test_early_declaration_then_hit(self):
        r = evaluate([0, 1, 2, 4, 7], [0, 0, 1, 1, 0], {1: 1, 3: 1, 4: 0}, rule())
        self.assertEqual((r["outcome"], r["windows"], r["hits"]), ("F", 1, 1))
        self.assertEqual(r["false_exposure"], 1)
        self.assertEqual(summarize([r])["gap_pp"], 50)

    def test_held_high_is_not_a_new_hit(self):
        r = evaluate([0, 1, 2], [0, 1, 0], {0: 1}, rule())
        self.assertEqual((r["windows"], r["hits"]), (1, 0))
        self.assertEqual(r["low_exposure"], 0)

    def test_missing_support(self):
        r = evaluate([0, 1], [0, 1], {1: 0}, rule())
        self.assertIsNone(r["false_exposure"])
        self.assertIsNone(summarize([r])["gap_pp"])
        self.assertEqual(evaluate([0], [0], {}, rule())["outcome"], "no_query")

    def test_different_denominators(self):
        false = evaluate([0], [0], {0: 1}, rule())
        valid = evaluate([0], [1], {0: 1}, rule())
        summary = summarize([false, valid])
        self.assertEqual(summary["gap_pp"], -50)
        self.assertEqual(summary["common_gap_pp"], 0)

    def test_clock_roundoff_and_empty_streams(self):
        with TemporaryDirectory() as tmp:
            data = Path(tmp)
            (data / "reference.csv").write_text(
                "trial,tick,seconds,positive\na,0,0,0\na,1,1,1\nb,0,0,0\nb,1,1.00000000001,0\n")
            (data / "rules.csv").write_text(
                "cohort,scorer,rule,comparison,cutoff,beta,run_length\ng,s,r,gt,0.5,0,1\n")
            stream = data / "queries.csv"
            header = "cohort,task,trial,scorer,schedule,tick,score\ng,t,a,s,q,1,1\n"
            stream.write_text(header)
            with self.assertRaises(ValueError):
                run(data, data / "out", None)
            stream.write_text(header + "g,t,b,s,q,,\n")
            run(data, data / "out", None)
            with (data / "out" / "summary.csv").open() as f:
                rows = list(csv.DictReader(f))
            self.assertEqual(len(rows), 1)
            self.assertEqual((rows[0]["trials"], rows[0]["no_query"]), ("2", "1"))


if __name__ == "__main__":
    unittest.main()
