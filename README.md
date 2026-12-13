# ChemSpace

**Computationally understand how molecules form, react, transform and organise across the environments of the universe through a virtual chemical environment of space**

How does carbon become a pair of fused rings in a cloud at 10 K? What changes when a molecule lands on an icy grain? Which traces of that chemistry could a telescope pick up?

ChemSpace is a research programme studying how molecules form, survive and change across interstellar clouds, icy surfaces and planetary atmospheres. The aim is to connect the physics of individual molecules to the chemical signatures of entire environments.

The first working model explores **TMC-1**, a cold molecular cloud in Taurus. Its most interesting results so far are the molecules it struggles to explain.

[Explore the first run](runs/tmc1-aromatics/iteration_001/report.md) · [Run the model](#run-the-model) · [Research areas](#the-wider-research-programme) · [Engine documentation](ENGINE.md)

## How do you build a second ring?

Astronomers have detected both benzonitrile, which has one aromatic ring, and 1-cyanonaphthalene, which has two fused rings, in TMC-1. Can the chemistry in our model account for both in the same cloud?

We started with the UMIST RATE22 reaction network, added [candidate routes for aromatic molecules](data/extensions/aromatics_SOURCES.md), and followed **753 chemical species through 8,858 reactions**. At the time that best fits the full set of detections, about 203,000 model years, two predictions tell very different stories.

| Molecule | Observed abundance | Model abundance | How far below observation? |
| --- | ---: | ---: | ---: |
| Benzonitrile | 1.73 × 10⁻¹⁰ | 5.10 × 10⁻¹³ | 340 times |
| 1-Cyanonaphthalene | 7.35 × 10⁻¹¹ | 1.65 × 10⁻¹⁹ | 445 million times |

Abundances are relative to molecular hydrogen. The [observational estimates](data/observations/tmc1_aromatics.csv) differ by a factor of about **2.4**. The model puts the two molecules **over three million times** apart.

Where does the model lose so much carbon on the way to a second ring? One route in the [first analysis](runs/tmc1-aromatics/iteration_001/report.md) leads back to a much smaller molecule.

```mermaid
flowchart LR
    A["Ethylene · C₂H₄"] -->|"+ C₂H"| B["Vinylacetylene · C₄H₄"]
    B -->|"+ phenyl"| C["Naphthalene · C₁₀H₈"]
    C -->|"+ CN"| D["1-Cyanonaphthalene"]
```

This diagram follows one possible route and omits byproducts. It suggests a test. If we increase the supply of ethylene in the model, does more carbon reach naphthalene? And do the predictions for the rest of the cloud still hold up?

## The wider research programme

The same molecule can spend part of its life in a gas, bind to ice, absorb ultraviolet light or break apart in a collision. Following that history means connecting several kinds of calculation.

| Research area | Questions ChemSpace aims to answer |
| --- | --- |
| Molecular structure and quantum chemistry | Which arrangements of the same atoms are stable? Which reaction barriers can be crossed at very low temperatures? |
| Dust and ice | How strongly does a molecule bind to different sites on a grain? Can it move, react or return to the gas? |
| Photochemistry and planetary atmospheres | How does the spectrum of the host star change which molecules survive at different altitudes? |
| Chemical networks | Which competing pathways carry most of the material into a molecule, and how does that change over time? |
| Spectroscopy and observations | Which spectral lines or ice absorption bands could distinguish two explanations for the same chemistry? |
| Prebiotic chemistry | Could a proposed sequence of reactions produce an appreciable amount of a precursor within the lifetime of its environment? |

The long-term goal is a shared molecular library. A calculation made to explain one cloud should be useful elsewhere, with its method, source, uncertainty and range of validity attached.

## What works today

The [v0.1 engine](src/chemspace) follows a single homogeneous parcel of gas under fixed physical conditions. It includes hydrogen formation on grains. Detailed ice chemistry, quantum chemical calculations, atmospheric transport and synthetic spectra are planned research directions.

1. **Simulate a cloud.** Follow molecular abundances through time and inspect which reactions produce or destroy each species.
2. **Compare with observations.** Score predictions against detections and upper limits. Check the solver separately against published model abundances.
3. **Investigate discrepancies.** Vary reaction rates across many simulations, identify influential reactions and trace the supply of precursor molecules.
4. **Test a hypothesis.** Add candidate reactions or hold a precursor at a chosen abundance. A researcher can record a measured or calculated rate with its source for subsequent runs.

The engine ranks follow-up calculations. Researchers choose which to pursue, perform them and evaluate the results. A large discrepancy alone cannot distinguish a missing reaction from an inaccurate rate, an omitted physical process or a poor description of the cloud.

## Run the model

From the repository root, use [uv](https://docs.astral.sh/uv/) to create an environment and install the engine. The package supports Python 3.11 and later.

```sh
uv venv --python 3.13
uv pip install -e ".[dev]"
```

Run the standard TMC-1 model, then add the aromatic reactions and observations used above.

```sh
uv run --no-sync chemspace baseline
uv run --no-sync chemspace baseline --ext data/extensions/aromatics_candidates.csv --obs data/observations/tmc1_aromatics.csv --targets "C6H5CN,1-C10H7CN,c-C9H8"
```

Read the last column, `dlog`, as the difference between predicted and observed abundances on a base-10 logarithmic scale. A value of −2 means the model predicts one hundredth of the observed abundance.

To try the ethylene experiment, append `--clamp "C2H4=1e-9"` to the second command. This deliberately holds ethylene at one molecule per billion H₂ molecules. Compare the target abundances **and** the number of species within a factor of ten of observations. This is a hypothetical abundance. In our test, predicted 1-cyanonaphthalene rose by **125 times** and the number of detections matched within a factor of ten rose from **56 to 63**. Even then, the model produced about **3.6 million times too little** 1-cyanonaphthalene. Increasing the supply of one precursor helped, but left most of the discrepancy unexplained.

For the full sensitivity analysis, see the [aromatic run instructions](ENGINE.md#aromatic-ladder-flagship). Run the test suite with `uv run --no-sync python -m pytest -q`.

## Reading the evidence

The [saved aromatic run](runs/tmc1-aromatics/iteration_001/report.md) makes two comparisons that answer different questions.

- **Can we reproduce another calculation?** At 160,000 years, 74% of 145 species agreed with the published RATE22 model within a factor of two.
- **Can we explain the cloud?** At the best-fitting time, 56 of 136 detected species agreed with observations within a factor of ten.

Both figures matter. The first helps check the implementation. The second shows how much chemistry remains unexplained. At 10 K, the run also used 583 rate fits outside their validated temperature ranges, an important limitation when interpreting individual pathways.

### Data and methods

- [UMIST Database for Astrochemistry](https://umistdatabase.uk/downloads) and [Millar et al. (2024)](https://arxiv.org/abs/2311.03936) provide the starting network and reference calculation.
- [Observation tables](data/observations) contain the adopted abundances, upper limits and source references.
- [Aromatic reaction notes](data/extensions/aromatics_SOURCES.md) document the sources and assumptions behind the extension.
- [Engine guide](ENGINE.md) covers the solver, sensitivity analysis, rate library and known limitations.
