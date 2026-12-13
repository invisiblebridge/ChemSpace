# ChemSpace

**Computationally understand how molecules form, react, transform and organise across the environments of the universe through a virtual chemical environment of space**

How does carbon become a pair of fused rings in a cloud at 10 K? What changes when a molecule lands on an icy grain? Which traces of that chemistry could a telescope pick up?

ChemSpace is a research programme studying how molecules form, survive and change across interstellar clouds, icy surfaces and planetary atmospheres. The aim is to connect the physics of individual molecules to the chemical signatures of entire environments.

The first working model explores **TMC-1**, a cold molecular cloud in Taurus. Its most interesting results so far are the molecules it struggles to explain, and how much changed once molecules were allowed to freeze onto dust.

[Read the findings](runs/tmc1-aromatics/FINDINGS.md) · [Run the model](#run-the-model) · [Research areas](#the-wider-research-programme) · [Engine documentation](ENGINE.md)

## How do you build a second ring?

Astronomers have detected both benzonitrile, which has one aromatic ring, and 1-cyanonaphthalene, which has two fused rings, in TMC-1. Can the chemistry in our model account for both in the same cloud?

We started with the UMIST RATE22 reaction network, added [candidate routes for aromatic molecules](data/extensions/aromatics_SOURCES.md), and followed **753 chemical species through 8,858 reactions**, all in the gas phase. In the [first run](runs/tmc1-aromatics/iteration_001/report.md), at the time that best fits the full set of detections, about 203,000 model years, two predictions tell very different stories.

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

This diagram follows one possible route and omits byproducts. It suggests a test. If we increase the supply of ethylene in the model, does more carbon reach naphthalene? And do the predictions for the rest of the cloud still hold up? ([Try it below.](#run-the-model) It helps, but nowhere near enough.)

## What changes on an icy grain?

For the single ring, the trail led to a different small molecule: **propyne** (CH₃CCH). Benzonitrile can be built from it through a chain of ion reactions, but the gas-phase model makes about **4,600 times too little** propyne. A deliberate test, holding propyne at its observed abundance, brought benzonitrile from 340 times too low to about 6 times too low. So the question became: where does the propyne come from?

One proposed answer is the surface of dust grains. Carbon chains that land on ice can add hydrogen atoms one at a time, and a small fraction of the products leave the surface again as they form.

```mermaid
flowchart LR
    A["C₃ on ice"] -->|"+ H, + H, + H, + H"| B["Propyne on ice"]
    B -->|"released as it forms (~1%)"| C["Propyne gas"]
    C -->|"+ C₃H₃⁺"| D["C₆H₅⁺"]
    D -->|"+ H₂, + e⁻"| E["Benzene"]
    E -->|"+ CN"| F["Benzonitrile"]
```

We added a model of dust and ice: molecules freeze out, react on the surface and return to the gas. It uses binding energies and surface reactions from the open-source UCLCHEM code, plus the hydrogenation chain above. The same comparison now gives:

| | Gas only (first run) | With dust and ice |
| --- | ---: | ---: |
| Detected species within a factor of ten | 56 of 136 | **85 of 136** |
| Propyne, how far below observation | 4,600 times | **5 times** |
| Benzonitrile, how far below observation | 340 times | **26 times** |
| 1-Cyanonaphthalene, how far below observation | 445 million times | **14,000 times** |
| Methanol, how far below observation | 2 million times | **2 times** |
| Indene | not formed | **still not formed** |

The ice did what the propyne test predicted, and it improved much of the rest of the cloud at the same time. The two aromatic molecules are now about **1,300 times** apart instead of three million. Adding [2026 laboratory and theory results](data/extensions/benzene_routes_2026_SOURCES.md) for the benzene route brings benzonitrile to about 12 times too low.

Three cautions apply:
- **The best fit is now much later,** at about 1.5 million model years rather than 200,000. The best-fitting time is a shallow optimum, so the comparison should be read across a range of times, not one.
- **Some inputs are estimates.** Three binding energies on the propyne chain, and the fraction of products released from the ice, are uncertain.
- **The two-ring gap is still open.** The model is now so uncertain about the cyanonaphthalenes, around a factor of 1,000, that it cannot yet say whether chemistry is missing. Indene has no formation route at all in the current network.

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

The [engine](src/chemspace) follows a single parcel of gas and dust under fixed physical conditions.

1. **Simulate a cloud.** Follow molecular abundances through time, in the gas alone or with freeze-out and chemistry on icy grains, and inspect which reactions produce or destroy each species.
2. **Compare with observations.** Score predictions against detections and upper limits. Check the solver separately against published model abundances.
3. **Investigate discrepancies.** Vary reaction rates across many simulations, identify influential reactions and trace the supply of precursor molecules.
4. **Test a hypothesis.** Add candidate reactions or hold a precursor at a chosen abundance.
5. **Calculate what is missing.** Run quantum chemistry, rate theory, photochemistry and molecular dynamics calculations, and record each result in the shared library with its method and source. Subsequent runs use it automatically.

The first calculation to go all the way round that loop was the engine's top-ranked request: the rate of H₃⁺ + C. A computed polarisability of the carbon atom gave 2.06 × 10⁻⁹ cm³ s⁻¹, confirming the database value of 2.0 × 10⁻⁹ and narrowing its uncertainty. The same toolkit reproduces standard reference cases, from the dipole moment of water to Earth's ozone layer in a 1-D atmosphere model; the [engine guide](ENGINE.md#capabilities-foundations) lists each check.

The engine ranks follow-up calculations, and it can run them, but researchers still choose which to pursue and evaluate the results. A large discrepancy alone cannot distinguish a missing reaction from an inaccurate rate, an omitted physical process or a poor description of the cloud.

## Run the model

From the repository root, use [uv](https://docs.astral.sh/uv/) to create an environment and install the engine. The package supports Python 3.11 and later.

```sh
uv venv --python 3.13
uv pip install -e ".[dev]"
```

Run the standard TMC-1 model, then add the aromatic reactions and observations used above, first in the gas alone and then with dust and ice.

```sh
uv run --no-sync chemspace baseline
uv run --no-sync chemspace baseline --ext data/extensions/aromatics_candidates.csv --obs data/observations/tmc1_aromatics.csv --targets "C6H5CN,1-C10H7CN,c-C9H8"
uv run --no-sync chemspace baseline --grains --ext data/extensions/aromatics_candidates.csv --obs data/observations/tmc1_aromatics.csv --targets "CH3CCH,C6H5CN,1-C10H7CN,c-C9H8,CH3OH"
```

Read the last column, `dlog`, as the difference between predicted and observed abundances on a base-10 logarithmic scale. A value of −2 means the model predicts one hundredth of the observed abundance.

To try the ethylene experiment, append `--clamp "C2H4=1e-9"` to the second command. This deliberately holds ethylene at one molecule per billion H₂ molecules. Compare the target abundances **and** the number of species within a factor of ten of observations. This is a hypothetical abundance. In our test, predicted 1-cyanonaphthalene rose by about **120 times** and the number of detections matched within a factor of ten rose from **56 to 63**. Even then, the model produced about **3.5 million times too little** 1-cyanonaphthalene. Increasing the supply of one precursor helped, but left most of the discrepancy unexplained. With dust and ice included (the third command), the same clamp makes the overall fit worse, from 85 to 73 species, so extra ethylene is not the missing ingredient.

For the full sensitivity analysis, see the [aromatic run instructions](ENGINE.md#aromatic-ladder-flagship). Run the test suite with `uv run --no-sync python -m pytest -q`. Quantum-chemistry calculations need [PySCF](https://pyscf.org), which runs on Linux and macOS (on Windows, under WSL); see the [engine guide](ENGINE.md#capabilities-foundations).

## Reading the evidence

The saved runs make comparisons that answer different questions.

- **Can we reproduce another calculation?** In the gas-only model at 160,000 years, 74% of 145 species agreed with the published RATE22 model within a factor of two. With dust and ice, agreement drops to about half, as it should: RATE22's reference model is gas-only.
- **Can we explain the cloud?** At the best-fitting time, 56 of 136 detected species agreed with observations within a factor of ten in the gas-only model, and 85 of 136 with dust and ice.
- **How confident is the model in its own prediction?** The [sensitivity runs](runs/tmc1-aromatics/iteration_003/report.md) vary every rate within its uncertainty. Where that spread is larger than the gap to observation, a "missing reaction" cannot yet be claimed.

All three matter. The first helps check the implementation. The second shows how much chemistry remains unexplained. The third says whether a gap is evidence or noise. At 10 K, the run also used 583 rate fits outside their validated temperature ranges, an important limitation when interpreting individual pathways. Results also shift slightly as the library grows: after the H₃⁺ + C update, the gas-only best-fit time moves between about 90,000 and 200,000 years, because the fit is almost equally good across that range.

### Data and methods

- [UMIST Database for Astrochemistry](https://umistdatabase.uk/downloads) and [Millar et al. (2024)](https://arxiv.org/abs/2311.03936) provide the starting network and reference calculation.
- [Observation tables](data/observations) contain the adopted abundances, upper limits and source references.
- [Aromatic reaction notes](data/extensions/aromatics_SOURCES.md) and [2026 benzene-route notes](data/extensions/benzene_routes_2026_SOURCES.md) document the sources and assumptions behind the extensions.
- [Surface data](data/surface) come from the [UCLCHEM](https://github.com/uclchem/UCLCHEM) gas–grain code (MIT licence), with additions marked as estimates.
- [Findings](runs/tmc1-aromatics/FINDINGS.md) record each step of the aromatic investigation, including the hypothesis tests.
- [Engine guide](ENGINE.md) covers the solver, sensitivity analysis, rate library, calculation toolkit and known limitations.
