# Step 4 — Experimental evidence

Step 4 adds two patterning datasets to the clearing-dose and solution-kinetics records from Steps 1 and 2. The [offline evidence viewer](docs/evidence-preview.html) presents all four datasets in three views.

| View | What it shows |
| --- | --- |
| Fluorine-free patterning | Published i-line measurements for a fluorine-free resist, including feature dimensions and patterning dose. |
| Clearing dose and solution kinetics | Open-frame dose-to-clear measurements at 265 nm and solution-phase reaction rates. Each retains its formulation and measurement conditions. |
| EUV measurements | Reported patterning doses and roughness metrics for the Gen 2 resist, with source discrepancies documented in the evidence review. |

Dose-to-size is the exposure required to print a specified feature dimension. Open-frame dose-to-clear (`E0`) is the exposure required to clear an unpatterned film under specified development conditions. Use open-frame clearing measurements as inputs to the `E0` calibration fitter.

## Inspect the evidence

Open `docs/evidence-preview.html` directly in a browser. The file includes a snapshot of the records and can be viewed offline. On Linux, run this command from the repository root:

```bash
xdg-open docs/evidence-preview.html
```

## Regenerate the viewer

The generator reads four JSON records from `data/experiments/`. Regeneration requires the Step 1 clearing-dose record, the Step 2 solution-kinetics record, and both patterning records added in Step 4. The generator uses the Python standard library and requires a new output path.

To preview changes to the data, run:

```bash
preview_dir=$(mktemp -d)
python scripts/build_evidence_view.py --output "$preview_dir/evidence-preview.html"
xdg-open "$preview_dir/evidence-preview.html"
```

## Run the tests

Run the five evidence-view tests from the repository root:

```bash
python -m unittest discover -s tests -p 'test_evidence_view.py' -v
```

The tests check that patterning doses retain their measurement type, poor profiles remain visible, EUV roughness metrics and source discrepancies are preserved, and the generated HTML contains all three views and escapes source text.

To run the full repository test suite:

```bash
python -m pytest -q
```

## Data and source notes

- [Fluorine-free i-line patterning data](data/experiments/lu2025_fluorine_free_iline.json)
- [Gen 2 EUV patterning data](data/experiments/liu2025_nonpfas_euv_gen2.json)
- [Six-source evidence review](docs/evidence-cache-review.md), including the provisional choice of unbiased line-edge roughness (uLER) values, missing measurements, and the scope of each dataset for benchmarking or calibration.
