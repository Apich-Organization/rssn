"""Regression checks for the shared SDK fixture and its Julia mirror."""

from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from make_cases import HEADER, sync, validate
import run_conformance


COLUMNS = "\t".join(HEADER) + "\n"
ROW = "example\tcompute\t1 + 1\tsymbolic\t\t\t2\t\tok\n"


class ConformanceTableTests(unittest.TestCase):
    def test_check_is_read_only_and_sync_preserves_every_row(self):
        with TemporaryDirectory() as directory:
            table = Path(directory) / "cases.tsv"
            mirror = Path(directory) / "julia.tsv"
            data = (COLUMNS + ROW + ROW.replace("example", "new.example")).encode()
            table.write_bytes(data)
            mirror.write_bytes(b"old")
            with self.assertRaises(ValueError):
                sync(table, mirror, check=True)
            self.assertEqual(mirror.read_bytes(), b"old")
            self.assertEqual(sync(table, mirror, check=False), 2)
            self.assertEqual(sync(table, mirror, check=True), 2)
            self.assertEqual(table.read_bytes(), data)
            self.assertEqual(mirror.read_bytes(), data)

    def test_rejects_empty_truncated_duplicate_and_unrecorded_cases(self):
        for body in ("", "broken\n", ROW + ROW, ROW.replace("\t2\t", "\t\t")):
            with self.subTest(body=body), self.assertRaises(ValueError):
                validate((COLUMNS + body).encode())

    def test_record_never_turns_a_failure_into_an_expected_result(self):
        with TemporaryDirectory() as directory:
            table = Path(directory) / "cases.tsv"
            data = (COLUMNS + ROW).encode()
            table.write_bytes(data)
            failure = {"expect_status": "parse", "expect_text": "", "expect_value": ""}
            with patch.object(run_conformance, "run_case", return_value=failure), redirect_stdout(StringIO()):
                self.assertEqual(run_conformance.main(["--record", "--cases", str(table)]), 1)
            self.assertEqual(table.read_bytes(), data)


if __name__ == "__main__":
    unittest.main()
