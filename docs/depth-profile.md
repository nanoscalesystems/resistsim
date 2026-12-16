# Reconstructed resist depth profiles

A lateral simulation follows position x across a repeating mask pattern.
This analysis follows depth z from the air surface to the substrate in one
already reconstructed signal. Keep each specimen, process stage and probe
channel separate. Include both film boundaries. A process export with
`x_nm` cannot substitute for a depth measurement.

[Interactive depth analysis](https://nanoscale.systems/research/resistsim/simulator/#depth-profiles)

## Reproduce a comparison

With resistsim installed in an active Python environment, run the synthetic example
from the repository root.

```sh
python -m resistsim.depth_profile examples/depth_profile_synthetic.csv
python -m unittest discover -s tests -p test_depth_profile.py -v
```

The same command accepts the version 1 JSON saved by **Export inputs and fits**.
It recalculates all four fits from the rows and ignores the stored scores.
Redirect stdout to a new file to keep the original observations intact.

```sh
python -m resistsim.depth_profile resist-depth-profile.json > recomputed.json
```

The CSV header must be `depth_nm,signal,sigma`. Supply 12 to 1,200 distinct
nonnegative depths, a finite signal and a positive standard uncertainty in
signal units. Use unquoted decimal numbers. Rows are sorted by depth.
With sigma set to 1 for equal weights, interpret error in signal units.

```python
from pathlib import Path
from resistsim.depth_profile import compare_profiles

data = Path("examples/depth_profile_synthetic.csv").read_text()
for result in compare_profiles(data):
    print(result["name"], result["score"], result["length_nm"])
```

## Interpretation

The four candidates are a constant, a linear gradient, and an offset plus
a signed exponential at either sampled boundary. The weights are proportional
to 1/sigma². Each localized model searches 41 logarithmically spaced lengths
from 2.5% to 100% of the sampled span. A boundary result is flagged.

For each of four contiguous blocks, fit on the other three blocks and predict
the held-out signal. Each fold chooses its own length using training signals
only. The reported score is the pooled root mean square of prediction errors
divided by the individual sigmas. Lower is better. Reported lengths and fitted
curves use the full data. Nearly identical scores can exchange order across
platforms.

The bundled synthetic example has a broad buried feature. A narrower feature
can disappear almost entirely from training when the last block is withheld.
Inspect residuals and sampling coverage before interpreting the ranking.
Reconstructed points can share errors. This calculation omits cross-depth
covariance and instrument resolution. A fitted decay length alone cannot
establish a diffusion coefficient, species concentration, or intermixing width.
Independent specimens and a measurement uncertainty budget are still needed
for qualification.
