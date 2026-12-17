# Continuous positive-tone development

The optional `resistsim.development` module starts with the deprotected fraction after post-exposure bake (PEB). It predicts how much film would remain for **assumed** dissolution rates. The existing process pipeline still reports the width at a fixed deprotection threshold. Its process windows and stochastic results are unchanged.

## Run the example

From the repository root with the package installed in your Python environment, run

```bash
python examples/11_continuous_development.py
python examples/11_continuous_development.py --time 10
python examples/11_continuous_development.py --json > result.json
python examples/11_continuous_development.py result.json --time 60
```

You can also pass a deterministic process JSON from the [browser interface](https://nanoscale.systems/research/resistsim/simulator/#development). A saved development JSON includes its source process and developer settings. Reopening it recomputes the development results. The upstream profile and original threshold CD are supplied inputs. File import does not verify their provenance.

The synthetic example uses a 44 nm pitch, 22 nm clear space, 13.5 nm wavelength, NA 0.33, circular source with σ = 0.6, zero defocus, 30 mJ/cm² exposure, 100 °C bake for 60 s and 5 nm diffusion length. The reference threshold is 0.5. The 30 nm post-bake film and the rate parameters below are illustrative.

| Development time (s) | Center film (nm) | Cleared width (nm) | Threshold width (nm) |
|---:|---:|---:|---:|
| 0 | 30.00 | 0.00 | 24.96 |
| 10 | 11.05 | 0.00 | 24.96 |
| 20 | 0.00 | 20.19 | 24.96 |
| 30 | 0.00 | 24.17 | 24.96 |
| 60 | 0.00 | 27.01 | 24.96 |

## Model and units

For a uniform film of initial thickness H₀, each lateral sample x is an independent vertical column. The fraction f(x) after bake sets the constant removal rate R. The equations use the following endpoint parameterization of the original Mack law described in [C. Mack, Stochastic approach to modeling photoresist development (2009), p. 1124](https://www.lithoguru.com/scientist/litho_papers/2009_Stochastic_approach_to_modeling_photoresist_development.pdf#page=3).

```text
a = (n + 1) / (n - 1) × f_i^n
R(f) = R₀ + (R₁ - R₀) × (1 + a) f^n / (a + f^n)
H(x,t) = max(0, H₀ - R(f(x)) t)
```

Here f serves as a proxy for 1 − m. R₀ is the dark rate (0.02 nm/s) and R₁ the total rate at f = 1 (2 nm/s). The coefficient multiplying the normalized response is R₁ − R₀. The shape parameters are the inflection fraction f_i = 0.5 and exponent n = 6. The inflection fraction is independent of the original threshold. With equal rates the response is constant. At zero rate the film remains unchanged.

Development time defaults to 30 s. Python supports 0–3600 s, and the browser slider covers 0–120 s in 0.1 s steps. These are software limits. They carry no process recommendation.

The substrate opening is the connected cleared interval containing x = 0 on a periodic pitch. Edge positions use linear interpolation of R t − H₀ before clipping. The grid runs from −pitch/2 to just below +pitch/2, with an even sample count and uniform spacing. A single zero-width crossing is closed. A completely cleared pitch is marked merged and its width equals the pitch. Neither case has a bounded edge pair. `center_clear_s` gives H₀/R at x = 0, or null for zero rate. Results near first clearing can be sensitive to grid spacing.

## API and interchange

```python
from resistsim.development import Developer, develop_pattern

d = Developer(film_nm=1, time_s=1, dark_nm_s=0, fast_nm_s=2)
result = develop_pattern([-2, -1, 0, 1], [0, 0, 1, 0], d)
assert result["edges_nm"] == [-0.5, 0.5]
```

`develop_process(process, developer)` uses the deterministic EUV schema 2 fields `inputs`, `fixed`, `profiles.x_nm`, `profiles.deprotected` and `metrics.space_cd_nm`. Its output identifies the model as `vertical-mack-v1`, records `calibrated=false` and contains the developer, pattern and open-frame sweep. The example CLI adds the original process on JSON export. Pattern CSV and sweep CSV from the interface use numeric columns and # metadata lines.

The open-frame sweep recomputes uniform unit-intensity exposures at 0–200 mJ/cm² in steps of 1. It uses the same bake temperature, duration and fixed chemistry with instant quenching. Uniform fields are unchanged by diffusion. The sweep assumes a constant starting thickness at every dose. It is independent of the mask, patterned profile and CD threshold.

## Evidence required for calibration

The [Yu et al. film data](https://doi.org/10.48804/3OFFSV) describe thickness before development. They cannot determine development rates. The current example contains no measured rate or inferred uncertainty. The model neglects depth gradients, developer transport, swelling, lateral erosion, induction time and substrate effects. It cannot resolve physical sidewall angles.

For one coded formulation and matched process, record post-bake and post-development thickness versus dose at several development times. Include dark and high-dose controls, individual replicates, sample identifiers, bake and developer conditions, metrology uncertainty and the thickness detection limit. Treat readings below that limit as censored. Use independent fields or samples for each destructive measurement. Reserve an independent time or run for prediction checks before fitting.

Thickness alone may constrain the product of chemistry response and dissolution selectivity. Independent deprotection measurements help separate them. Test patterned widths separately before using an open-frame fit for pattern prediction.
