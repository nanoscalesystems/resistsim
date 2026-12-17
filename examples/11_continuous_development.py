"""Run the synthetic reference or recompute a saved process/development JSON."""
import argparse
import json
from pathlib import Path

import numpy as np

from resistsim import acid_fraction, aerial_image_1d, peb_1d, space_cd
from resistsim.development import Developer, develop_process


def example():
    x = np.arange(-22., 22., .25)
    intensity = aerial_image_1d(44, 22, 13.5, .33, .6, x)
    f = peb_1d(acid_fraction(intensity, 30, .05), .25, 60, 100, 30, .05,
               diff_len_nm=5, quencher=.1, n_steps=200)
    return dict(schema=2,
                inputs=dict(pitch=44, space=22, na=.33, sigma=.6, defocus=0,
                            temperature=100, time=60, threshold=.5, dose=30, diffusion=5),
                fixed=dict(wavelength_nm=13.5, dill_c_cm2_mj=.05, quencher=.1,
                           ea_kcal_mol=30, k_ref=.05, reference_temperature_c=100,
                           bake_steps=200, sigma_in=0),
                profiles=dict(x_nm=x.tolist(), deprotected=f.tolist()),
                metrics=dict(space_cd_nm=float(space_cd(x, f, .5))))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path, nargs="?")
    parser.add_argument("--time", type=float, help="Override development time in seconds")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    try:
        src = json.loads(args.file.read_text(encoding="utf-8")) if args.file else example()
        process = src.get("process", src)
        settings = dict(src.get("developer", {}))
        if args.time is not None:
            settings["time_s"] = args.time
        out = develop_process(process, Developer(**settings))
        if args.json:
            print(json.dumps(dict(out, process=process), allow_nan=False))
        else:
            pattern = out["pattern"]
            print("Illustrative positive-tone development, uncalibrated")
            print("Development time (s)", out["developer"]["time_s"])
            print("Threshold space CD (nm)", round(process["metrics"]["space_cd_nm"], 4))
            print("Cleared space CD (nm)", round(pattern["cd_nm"], 4), pattern["state"])
            print("Center film (nm)", round(pattern["remaining_nm"][len(pattern["x_nm"])//2], 4))
    except (ValueError, TypeError, KeyError, OSError, AttributeError) as exc:
        parser.error(str(exc))
