# resistsim

[![tests](https://github.com/nanoscalesystems/resistsim/actions/workflows/ci.yml/badge.svg)](https://github.com/nanoscalesystems/resistsim/actions/workflows/ci.yml)

`resistsim` is an open-source Python library for studying how a mask pattern becomes a printed feature in a chemically amplified photoresist. It connects optical imaging, photoacid generation, post-exposure bake and development. A stochastic model adds molecular-scale variation to examine edge roughness and local printing failures.

**Research status — v0.3.** The default parameters illustrate process trends. Predicting absolute dose, printed dimensions or failure probability for a particular resist requires formulation-specific calibration and independent validation.

A browser interface for `resistsim` is available at <https://nanoscale.systems/research/resistsim/simulator/>.

Maintained by [NanoScale.Systems](https://github.com/nanoscalesystems). Lead author: [Fazil (@phazyl)](https://github.com/phazyl).

## Continuous development

[Explore film removal](docs/continuous-development.md) after exposure and bake.
Compare the cleared width at the substrate with the existing threshold CD.
The optional model assumes independent vertical columns and illustrative rates.
It leaves the default threshold pipeline and its process windows unchanged.

[Try the development model](https://nanoscale.systems/research/resistsim/simulator/#development)

## Resist depth profiles

[Compare reconstructed depth profiles](docs/depth-profile.md) from CSV or
recompute fits from an exported JSON file. The depth analysis uses measured
or synthetic signals and runs independently of the lateral process simulation.

[Open the browser interface](https://nanoscale.systems/research/resistsim/simulator/#depth-profiles)

## Quick start

From the repository root on Linux or macOS:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e ".[dev]"
python -m pytest -q
python examples/01_aerial_image.py
```

If you already have a `.venv` for this repository, start with the activation command. The first example calculates the aerial image of a line-and-space pattern and reports contrast and normalized image log-slope (NILS) through focus.

## What the model calculates

The optical model describes dense parallel lines and spaces. Intensity varies across the lines and is constant along their length. The stochastic resist calculation adds an along-line coordinate, allowing an edge to wander or a feature to bridge or break locally.

| Stage | Model or output | Module |
| --- | --- | --- |
| Imaging | Partially coherent Abbe imaging with a thin mask, circular or annular illumination, and defocus | `imaging.py` |
| Exposure | Generated acid fraction `h = 1 - exp(-C * dose * I)`, where `I` is normalized local intensity | `exposure.py` |
| Post-exposure bake | Periodic Gaussian acid diffusion, Arrhenius deprotection, and instantaneous or finite-rate acid–quencher neutralization | `bake.py` |
| Development | A threshold on the deprotected fraction locates the printed edges and determines the space critical dimension (CD) | `pipeline.py` |
| Process window | Contrast, NILS, focus–exposure matrix, exposure latitude and depth of focus | `metrics.py`, `process_window.py` |
| Stochastics | Photon, acid-yield, photoacid generator (PAG) and quencher fluctuations. Edge extraction gives line-edge roughness (LER) and line-width roughness (LWR). | `stochastic.py` |
| Failures | Voxel-scale bridge and break counts with Wilson intervals | `failure.py` |
| Material data | Sourced activation energies, clearing doses, pKa values and conditional rate fits | `registry.py`, `calibration.py` |

## Examples

The scripts are in [examples/](examples/).

| Script | Question |
| --- | --- |
| `01_aerial_image.py` | How do contrast and NILS change through focus? |
| `02_e0_calibration.py` | What effective deprotection rates reproduce published clearing doses under specified assumptions? |
| `03_process_window.py` | How does acid diffusion length affect exposure latitude? |
| `04_stochastic_roughness.py` | How does roughness from photon shot noise change with dose? |
| `05_noise_decomposition.py` | How much roughness does each modeled noise source produce on its own? |
| `06_quencher_rate.py` | How does finite-rate quenching compare with instantaneous quenching? |
| `07_quencher_diffusion.py` | How does quencher mobility affect the result? |
| `08_superadditivity.py` | Do noise contributions add in quadrature under hard and smooth limits on the available PAG pool? |
| `09_failure_vs_dose.py` | How do simulated bridge and break counts vary with dose? |

Run `python scripts/make_figures.py` to regenerate the example figures in `docs/figures/`.

## Experimental evidence and PFAS-free resists

The [offline evidence viewer](docs/evidence-preview.html) groups published observations by what was measured. Each record identifies the formulation, exposure wavelength and process conditions where reported. Descriptions such as *fluorine-free* and *PFAS-free* follow the source and identify whether the claim applies to a component or to the resist formulation.

| Evidence | What it supports |
| --- | --- |
| [265 nm open-frame clearing doses](data/experiments/liu2026_265nm_e0.json) | Comparison of measured clearing doses and reported non-clearing conditions with the exposure and bake model. The registry includes a PFAS-containing PAG and two reported PFAS-free PAGs. |
| [Solution-phase kinetics](docs/solution-kinetics.md) | Reconstruction of published monomer kinetics and examination of the assumptions required to transfer a solution activation energy to a resist film. |
| [Fluorine-free i-line patterning](data/experiments/lu2025_fluorine_free_iline.json) | Comparison of printed dimensions and profiles at the reported patterning doses. |
| [Gen 2 EUV patterning](data/experiments/liu2025_nonpfas_euv_gen2.json) | Formulation-specific patterning doses and roughness metrics. The [source review](docs/evidence-cache-review.md) documents discrepancies and missing measurements. |

**Clearing dose and dose-to-size answer different experimental questions.** Open-frame clearing dose (`E0`) measures the exposure required to clear an unpatterned film under specified development conditions. Dose-to-size measures the exposure required to print a target dimension in a pattern. The clearing-dose diagnostic uses open-frame observations.

### Reproduce the 265 nm consistency check

```bash
python scripts/calibration_consistency.py
python -m unittest discover -s tests -p 'test_calibration_evidence.py' -v
```

For the 4a / TPS-PFBuS formulation, the reported clearing doses are 25 mJ/cm² at a bake temperature of 100 °C and 110 mJ/cm² at 90 °C. With `C = 0.05 cm²/mJ`, `Q = 0.10` and the solution-monomer activation energy used as a film proxy, fitting the 100 °C observation yields no finite clearing dose at 90 °C.

Changing the assumed acid-generation coefficient changes that result. Multiple combinations of acid generation, quenching and bake reactivity can reproduce the two doses. The observations therefore constrain the model without uniquely determining the film properties. See the [consistency diagnostic](docs/calibration-evidence.md) and [two-dose identifiability analysis](docs/film-identifiability.md).

## Parameter provenance and model limits

- **Material parameters.** Registry entries include a citation and a status such as `literature`, `estimated` or `measured`. The `NAULLEAU_CAR` stochastic preset uses published modeling assumptions. [REFERENCES.md](REFERENCES.md) lists the sources.
- **Calibration.** Acid diffusion length, quencher loading and mobility, Dill C, the clearing threshold and deprotection rate prefactors remain assumptions or sweep parameters unless independently constrained for a named formulation. Effective rates fitted to clearing doses depend on those choices. The 265 nm and electron-beam evidence does not establish a PFAS-free EUV diffusion length or calibrate the full EUV exposure-to-development chain.
- **Optical and film geometry.** The model omits contacts, line ends, optical aberrations, 3D mask effects and variation through the resist depth. Threshold development locates an edge without calculating standing waves or time-dependent dissolution.
- **Stochastic response.** The model omits protecting-group fluctuations, secondary-electron transport and metrology-noise removal. Quenching is instantaneous by default. The finite-rate option assumes an immobile quencher unless a diffusion length is supplied. In the illustrative dose sweep, the roughness slope is about −0.6, compared with −0.5 for pure shot noise.
- **Rare failures.** One event changes the observed fraction by `1/N`, where `N` is the number of counted voxels. Zero observed events can still be consistent with a nonzero failure probability. The reported z-margins indicate trends. A rare-event estimator is planned.
- **Validation.** Numerical agreement checks cover the tested calculations. Published observations support the specific comparisons documented above. Testing predictive accuracy requires measurements reserved for independent validation.

## Research directions

The next calibration goal is to connect EUV exposure, film deprotection and development measurements for the same PFAS-free formulation. Film thickness measured after bake constrains shrinkage. Thickness measured after development, with the developer and process conditions recorded, can constrain clearing. The distinction matters because a film can shrink during bake before it ever encounters developer.

Other planned work includes comparisons with measured process windows, a rare-event failure estimator, depth-dependent dissolution, 2D optical imaging and formulation presets supported by experimental evidence.

## Data provenance

Experimental records distinguish reported measurements, digitized values, fitted parameters and assumptions. For values extracted from figures, document the source figure, units, extraction method and available uncertainty. The repository uses public sources.

## Related work

TorchLitho, TorchResist, OpenILT and LithographySimulator cover related work in differentiable imaging, analytical resist models and inverse lithography. Links are collected in [REFERENCES.md](REFERENCES.md).

## Citation and licence

See [CITATION.cff](CITATION.cff) for citation information. The software is licensed under Apache-2.0.
