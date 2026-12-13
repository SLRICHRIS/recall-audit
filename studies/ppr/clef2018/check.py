"""Verify the exploratory CLEF 2018 comparison offline without changing study files."""
import csv
import hashlib
import runpy
import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    manifest = (HERE / "original_inputs.sha256").read_text().splitlines()
    assert len(manifest) == 7
    for line in manifest:
        digest, name = line.split()
        actual = hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
        assert digest == actual, f"Hash mismatch in {name}"
    print("PASS. All seven original inputs and programs match.", flush=True)

    source = ROOT / "studies" / "confirmation"
    decimal = runpy.run_path(str(source / "replay.py"))["dec"]
    with (source / "topics.csv").open(newline="") as stream:
        archived = {
            (row["ranking"], row["topic"]): row
            for row in csv.DictReader(stream)
            if row["method"] == "Retained" and row["design"] == "25"
        }
    checked = set()
    for line in (HERE / "retained_exact.txt").read_text().splitlines():
        rank, depth, topic, work, risk = line.split()
        key = (rank, topic)
        assert depth == "25" and key not in checked
        checked.add(key)
        assert decimal(Fraction(work)) == archived[key]["expected_judgments"], key
        assert decimal(Fraction(risk)) == archived[key]["shortfall_probability"], key
    assert len(checked) == 60 and archived.keys() == checked
    print("PASS. The 60 Retained work and risk pairs match the archived results.", flush=True)

    # The data-preparation and table scripts write to their own directory.
    # Use a disposable copy so the published data remain unchanged.
    with tempfile.TemporaryDirectory() as folder:
        work = Path(folder)
        files = (
            "prepare.py", "compare.py", "summarize.py", "verify_cross.py",
            "all_exact.txt", "retained_exact.txt", "all_approx.txt", "forward.txt",
        )
        for name in files:
            shutil.copyfile(HERE / name, work / name)

        def run(script, *args):
            return subprocess.check_output(
                [sys.executable, "-ISB", str(work / script), *args],
                cwd=work, text=True,
            )

        def check_files(*names):
            for name in names:
                assert (work / name).read_bytes() == (HERE / name).read_bytes(), name

        run("prepare.py", str(ROOT))
        check_files("cases.txt", "independent.cpp", "intersect.cpp")
        print("PASS. Both first-pass rosters and the adjusted solvers match.")
        print(run("compare.py").splitlines()[1])
        print(run("verify_cross.py").strip())
        run("summarize.py")
        check_files("summary.csv", "topics.csv", "leave_one_out.csv")
        print("PASS. Rebuilt 4 pooled, 120 per-topic and 120 leave-one-out rows from integer counts.")


if __name__ == "__main__":
    main()
