"""Exercise queue boundaries and interrupted publish/replay without touching the live jobs."""

import csv
import json
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

import evidence as e
import handoff as h


def save(path, data):
    path.write_text(json.dumps(data), encoding="utf-8")


class HandoffTests(unittest.TestCase):
    def test_ownership_and_cutover(self):
        ids = [f"CHEMBL{i}" for i in range(1, 512)]
        queue = {"source_candidate_csv_sha256": e.FROZEN, "tail_floor_1based": e.FLOOR,
                 "tranches": [{"name": "tranche_0001", "positions_1based": [511, 510], "ids": ids[-1:-3:-1]}]}
        self.assertEqual(e.claims(queue, ids)["tranche_0001"], set(ids[-2:]))
        queue["tranches"][0]["positions_1based"] = [510, 511]
        with self.assertRaises(ValueError):
            e.claims(queue, ids)
        self.assertFalse(h.retirement_window(296, 0))
        self.assertTrue(h.retirement_window(297, 10))
        self.assertFalse(h.retirement_window(300, 80))
        self.assertTrue(h.retirement_window(311, 80))

    def test_half_pair_recovery_and_idempotent_merge(self):
        original = e.MAIN
        plan, all_jobs = e.runner.inputs(original)
        raw = e.read(original / "gnina_runs.json")
        prefix, tail = raw["jobs"][:2]
        ids = [prefix["id"], tail["id"]]
        source = {r["molecule_id"]: r for r in e.primary.read_rows(original / "candidates.csv")}
        jobs = {key: all_jobs[key] for key in ids}
        with tempfile.TemporaryDirectory() as tmp:
            main = Path(tmp) / "main"
            side = main / "acceleration"
            cohort = side / "tranche_0001"
            for folder, keys in ((main, ids), (cohort, ids[1:])):
                folder.mkdir(parents=True)
                for part in ("inputs", "poses", "logs"):
                    (folder / part).mkdir()
                with (folder / "candidates.csv").open("w", newline="", encoding="utf-8") as stream:
                    writer = csv.DictWriter(stream, source[ids[0]])
                    writer.writeheader()
                    writer.writerows(source[key] for key in keys)
                for key in keys:
                    shutil.copyfile(original / f"inputs/{key}.sdf", folder / f"inputs/{key}.sdf")
                save(folder / "selection.json", {"candidate_csv_sha256": e.runner.digest(folder / "candidates.csv"),
                                                 "n_new": len(keys), "n_ready": len(keys)})
            for row, directory in ((prefix, main), (tail, cohort)):
                key = row["id"]
                for file in (f"poses/{key}.sdf", f"logs/{key}.log"):
                    shutil.copyfile(original / file, directory / file)
                manifest = dict(raw, jobs=[row], candidate_csv_sha256=e.runner.digest(directory / "candidates.csv"))
                save(directory / "gnina_runs.json", manifest)
            frozen = e.runner.digest(main / "candidates.csv")
            save(side / "queue.json", {"source_candidate_csv_sha256": frozen, "tail_floor_1based": 2,
                 "tranches": [{"name": "tranche_0001", "positions_1based": [2], "ids": ids[1:], "stage": "verified"}]})
            # Simulate a crash after the first file copy but before the manifest commit.
            key = tail["id"]
            shutil.copyfile(cohort / f"logs/{key}.log", main / f"logs/{key}.log")
            with patch.multiple(e, MAIN=main, HERE=side, FROZEN=frozen, FLOOR=2):
                e.merge(plan, jobs, source)
                self.assertEqual(e.read(main / "gnina_runs.json")["jobs"], [prefix, tail])
                e.merge(plan, jobs, source)
                self.assertEqual(e.read(main / "gnina_runs.json")["jobs"], [prefix, tail])
                before = e.runner.digest(main / "gnina_runs.json")
                (cohort / f"logs/{key}.log").write_text("corrupt", encoding="utf-8")
                with self.assertRaises(ValueError):
                    e.merge(plan, jobs, source)
                self.assertEqual(e.runner.digest(main / "gnina_runs.json"), before)


if __name__ == "__main__":
    unittest.main()
