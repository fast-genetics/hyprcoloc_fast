"""Exercise the command-line validators with small intact and damaged inputs."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1] / "validation"
EXACT = ROOT / "public/compare.py"
MODES = ROOT / "public/compare_modes.py"
INPUTS = ROOT / "golden/check_inputs.py"
HEADER = ("region\tn_traits\tn_variants\titeration\ttraits\tposterior_prob\tregional_prob\t"
          "candidate_snp\tposterior_explained_by_snp\tdropped_trait\n")
ROW = "A\t2\t3\t1\tT1, T2\t0x1p-1\t1\trs1\t1\tNA\n"
ERROR = "B\t2\t3\tError: example\n"
MESSAGE = "B: Error: example\n"
SCORES = "region\titeration\tsnp\tscore\n"
SCORE = "A\t1\trs1\t0x1p-1\n"


class Validators(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def check(self, code, script, *args):
        proc = subprocess.run([sys.executable, script, *args], text=True, capture_output=True)
        self.assertEqual(proc.returncode, code, proc.stdout + proc.stderr)

    def compare(self, code, script, a, b, log=None, scores=False):
        args = ["--scores"] if scores else []
        for name, text in (("a", a), ("b", b), ("log", log)):
            if text is not None:
                path = self.root / name
                path.write_text(text)
                args.append(path)
        self.check(code, script, *args)

    def test_error_messages(self):
        result = HEADER + ROW
        self.compare(0, EXACT, result + ERROR, result, MESSAGE)
        for log in (None, "", MESSAGE * 2, "B: Error: changed\n", MESSAGE + "C: Error: extra\n"):
            with self.subTest(log=log):
                self.compare(1, EXACT, result + ERROR, result, log)
        self.compare(1, EXACT, result, result, MESSAGE)

    def test_evidence(self):
        for script in (EXACT, MODES):
            for a, b in (("", ""), (HEADER, HEADER), (HEADER + ROW, HEADER.upper() + ROW),
                         (HEADER + "A\t2\n", HEADER + "A\t2\n")):
                with self.subTest(script=script, a=a, b=b):
                    self.compare(1, script, a, b)

    def test_region_order_and_stops(self):
        extra = ROW.replace("A\t", "B\t", 1)
        for script in (EXACT, MODES):
            with self.subTest(script=script):
                self.compare(0, script, HEADER + ROW, HEADER + ROW)
                self.compare(1, script, HEADER + ROW + extra, HEADER + extra + ROW)
        self.compare(0, MODES, HEADER + ROW, HEADER + ROW + extra, MESSAGE)
        self.compare(1, MODES, HEADER + ROW, HEADER + ROW, MESSAGE)
        self.compare(1, MODES, HEADER + ROW, HEADER + ROW + extra)

    def test_no_branch_and_bound(self):
        # Without iteration, the column after candidate_snp is still a probability.
        header = HEADER.replace("iteration\t", "").replace("\tdropped_trait", "")
        result = header + "A\t2\t3\tT1, T2\t0.5\t1\trs1\t0.8\n"
        self.compare(1, MODES, result, result.replace("0.8", "0.1"))
        self.compare(0, MODES, result, result.replace("rs1", "rs2"))

    def test_scores(self):
        a = SCORES + SCORE
        longer = a + SCORE.replace("rs1", "rs2")
        self.compare(0, MODES, a, a.replace("0x1p-1", "0.50000000001"), scores=True)
        for x, y in ((longer, a), (a, longer), (SCORES, SCORES), (a, a.replace("rs1", "rs2")),
                     (a, a.replace("0x1p-1", "0.51")), (a, a.replace("0x1p-1", "NaN"))):
            with self.subTest(a=x, b=y):
                self.compare(1, MODES, x, y, scores=True)

    def test_input_dumps(self):
        self.check(1, INPUTS, self.root / "absent")
        case = self.root / "case"
        dumps = case / "expected"
        dumps.mkdir(parents=True)
        for name in ("betas.tsv", "ses.tsv"):
            (case / name).write_text("snp\tT1\tT2\nrs1\t1\t0.5\n")
            path = dumps / ("input." + name + ".txt")
            path.write_text("input$T1 0x1p+0\ninput$T2 0x1p-1\n")
        self.check(0, INPUTS, self.root)
        for text in ("input$T1 0x1p+0\ninput$T2 0x1p-2\n", "input$T1 0x1p+0\n", ""):
            with self.subTest(text=text):
                path.write_text(text)
                self.check(1, INPUTS, self.root)
        path.unlink()
        self.check(1, INPUTS, self.root)


if __name__ == "__main__":
    unittest.main()
