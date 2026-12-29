"""Fast tests with synthetic inputs only. Run with the primary environment."""

import hashlib
import io
import json
import sys
import tempfile
import unittest
from fractions import Fraction
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "engine"))
import calibrate
import head_only
import reference_audit
import reproduce
import sources
import verify
import waveforms

BASE = Path(__file__).resolve().parents[1]


class SensorTests(unittest.TestCase):
    def test_step_and_stride_share_peaks(self):
        intervals = np.array([0.4, 0.6, 0.4, 0.6, 0.4])
        self.assertEqual(waveforms.estimates(intervals), (150, 120))
        self.assertTrue(np.isnan(waveforms.estimates(intervals[:2])[1]))
        self.assertTrue(all(np.isnan(waveforms.estimates(intervals[:1]))))

    def test_same_ticks_can_change_classification(self):
        # One long gap changes elapsed cadence, leaving the median step unchanged.
        ticks = [50, 50, 75, 50]
        step = Fraction(6000, 50)
        elapsed = Fraction(6000 * len(ticks), sum(ticks))
        reading = Fraction(125)
        self.assertEqual(abs(reading - step), 5)
        self.assertGreater(abs(reading - elapsed), 5)

    def test_one_to_one_matching(self):
        # Equal overlap goes to the earlier reference segment. No reuse.
        self.assertEqual(head_only.assignment([(0, 2), (2, 4)], [(1, 3)]), {0: 0})
        self.assertEqual(head_only.assignment([(0, 2), (2, 4)], [(1.01, 2.99)]), {})
        self.assertEqual(
            head_only.assignment([(0, 5), (5, 9)], [(0, 1.1), (1.1, 6.1)]), {0: 0, 1: 1}
        )
        self.assertEqual(head_only.assignment([(0, 2)], []), {})

    def test_short_packet_gap_and_long_gap(self):
        a = np.ones((22, 3))
        a[2:7, :] = np.nan
        a[10:16, :] = np.nan
        filled, usable = waveforms.fill(a, raw=True)
        self.assertTrue(np.isfinite(filled).all())
        self.assertTrue(usable[2:7].all())
        self.assertFalse(usable[10:16].any())

    def test_ordered_split_signature(self):
        columns = ["trial", "participant", "cohort", "visit", "sensor_type", "exclusion", "set"]
        df = pd.DataFrame(
            [["x", "A", "C", 1, "t", "", "dev"], ["y", "B", "C", 1, "t", "", "test"]],
            columns=columns,
        )
        self.assertNotEqual(calibrate.split_digest(df), calibrate.split_digest(df.iloc[::-1]))
        self.assertNotEqual(
            calibrate.split_digest(df), calibrate.split_digest(df.assign(set="dev"))
        )


class AuditTests(unittest.TestCase):
    def test_digest_rejects_a_missing_or_shifted_reading(self):
        a = pd.DataFrame({"x": [1.0, np.nan, 10.0], "y": [7.0, 8.0, 9.0]})
        expected = reference_audit.fingerprint(a)
        reference_audit.check("sample", a, expected)
        reference_audit.check("sample", a + 1e-14, expected)
        for diff in [a.fillna(0), a + 0.1, a.iloc[::-1]]:
            with self.assertRaises(ValueError):
                reference_audit.check("sample", diff, expected)

    def test_signature_ignores_newlines_but_detects_edited_result(self):
        with tempfile.TemporaryDirectory() as root:
            p = Path(root) / "a.csv"
            p.write_bytes(b"measure,count\nwithin,45\n")
            sig = verify.signature(p)
            p.write_bytes(b"measure,count\r\nwithin,45\r\n")
            self.assertEqual(sig, verify.signature(p))
            p.write_bytes(b"measure,count\nwithin,44\n")
            self.assertNotEqual(sig, verify.signature(p))

    def test_no_existing_results_are_replaced(self):
        with tempfile.TemporaryDirectory() as root:
            out = Path(root) / "run"
            out.mkdir()
            (out / "note").write_text("kept")
            with self.assertRaises(FileExistsError):
                reproduce.run(Path(root), out, Path(sys.executable), "none")
            self.assertEqual((out / "note").read_text(), "kept")

    def test_known_frames_and_stages(self):
        doc = json.loads((BASE / "engine/draws.json").read_text(encoding="utf8"))
        self.assertEqual(len(doc["rows"]), 9)
        self.assertTrue(all(row["B"] == 10000 for row in doc["rows"]))
        self.assertEqual(sum(item["n"] for item in doc["rows"][1:]), 183)
        stages = list(
            reproduce.steps(
                {"dataset.zip": Path("dataset.zip")},
                Path("private"),
                Path("out"),
                "detector",
                "all",
            )
        )
        mapping = dict(stages)
        self.assertEqual(len(stages), len(mapping))
        self.assertEqual(mapping["ionescu"][0], "detector")
        self.assertEqual(mapping["workflow"][0], "xelatex")

    def test_streamed_fetch_verifies_content_and_preserves_existing_files(self):
        content = b"0123456789"

        class Response(io.BytesIO):
            status = 206

        def fetch(req, timeout):
            start, end = map(int, req.get_header("Range")[6:].split("-"))
            result = Response(content[start : end + 1])
            result.headers = {"Content-Range": f"bytes {start}-{end}/{len(content)}"}
            return result

        spec = {
            "url": "https://example.invalid/data.zip",
            "doi": "test",
            "bytes": len(content),
            "sha256": hashlib.sha256(content).hexdigest(),
        }
        with (
            tempfile.TemporaryDirectory() as td,
            patch.object(sources, "urlopen", fetch),
            patch.object(sources, "CHUNK", 4),
        ):
            target = Path(td) / "test.zip"
            with self.assertRaises(ValueError):
                sources.download(target, {**spec, "sha256": "0" * 64})
            self.assertFalse(target.exists())
            sources.download(target, spec)
            self.assertEqual(target.read_bytes(), content)
            with self.assertRaises(FileExistsError):
                sources.download(target, spec)
            target.write_bytes(b"abcdefghij")
            with self.assertRaises(ValueError):
                sources.verify(target, spec)


if __name__ == "__main__":
    unittest.main()
