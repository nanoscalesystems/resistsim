import json
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from resistsim.depth_profile import compare_profiles, parse_profile


def series(func, sigma=1):
    return "depth_nm,signal,sigma\n" + "\n".join(
        f"{z},{func(z)},{sigma}" for z in reversed(range(41)))


class DepthProfileTests(unittest.TestCase):
    def test_flat_and_linear(self):
        self.assertEqual(compare_profiles(series(lambda z: 5))[0]["score"], 0)
        best = compare_profiles(series(lambda z: 5-z/40))[0]
        self.assertEqual(best["name"], "Linear")
        self.assertLess(best["score"], 1e-12)
        self.assertAlmostEqual(best["fitted"][0], 5)

    def test_both_interfaces_and_signed_amplitude(self):
        for name, boundary in [("Surface-localized", 0), ("Underlayer-localized", 40)]:
            length = math.sqrt(40)
            best = compare_profiles(series(lambda z: 1-.3*math.exp(-abs(z-boundary)/length)))[0]
            self.assertEqual(best["name"], name)
            self.assertAlmostEqual(best["length_nm"], length)
            self.assertFalse(best["at_grid_limit"])
            self.assertLess(best["score"], 1e-10)

    def test_grid_boundary_and_weights(self):
        def signal(z):
            return math.exp(-z/40)
        a, b = [compare_profiles(series(signal, s)) for s in (1, 2)]
        self.assertTrue(a[0]["at_grid_limit"])
        self.assertAlmostEqual(a[-1]["score"], 2*b[-1]["score"])

    def test_reject_invalid_profiles(self):
        valid = series(lambda z: 2)
        for bad in ("-1,2,1", "1,2,1", "0,2,0", "0,2,nan", "0,inf,1", "0,,1", "0,2,1,5"):
            with self.assertRaises(ValueError):
                compare_profiles(valid.replace("\n0,2,1", "\n"+bad))
        for bad in ("", "depth_nm,signal,sigma\n1,2,1", valid.replace("depth_nm", "x_nm")):
            with self.assertRaises(ValueError):
                parse_profile(bad)

    def test_browser_export_recomputes_instead_of_trusting_stored_fit(self):
        data = (Path(__file__).resolve().parents[1]/"examples/depth_profile_synthetic.csv").read_text()
        rows = [dict(z=z,y=y,s=s) for z,y,s in parse_profile(data)]
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/"profile.json"
            path.write_text(json.dumps(dict(version=1, rows=rows, models=[])))
            result = json.loads(subprocess.check_output(
                [sys.executable, "-m", "resistsim.depth_profile", str(path)]))
        self.assertEqual(result["models"], compare_profiles(data))
        self.assertEqual(result["models"][0]["name"], "Underlayer-localized")
