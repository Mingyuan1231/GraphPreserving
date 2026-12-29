# GraphPreserving.jl — Graph State Purification across Local Clifford Orbits

[![arXiv:2606.23809](https://img.shields.io/badge/arXiv-2606.23809-b31b1b.svg)](https://arxiv.org/abs/2606.23809)
[![Software DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.20777380-1682d4.svg)](https://doi.org/10.5281/zenodo.20777380)

**GraphPreserving.jl** is a Julia package for simulating **graph state purification**, a form of multipartite entanglement distillation. It tracks the stabilizer signs of each copy and applies factorized graph-preserving Clifford operations by permuting graph-basis labels. The package builds on [QuantumClifford.jl](https://github.com/QuantumSavory/QuantumClifford.jl) and [Graphs.jl](https://github.com/JuliaGraphs/Graphs.jl).

## Paper and software

This repository accompanies **[Efficient Graph State Purification with Factorized Graph-Preserving Operations across Local Clifford Orbits](https://arxiv.org/abs/2606.23809)** by **Mingyuan Wang, Guus Avis, Kenneth Goodenough, and Stefan Krastanov** (arXiv:2606.23809, 2026).

Two graph states in the same local Clifford (LC) orbit represent the same entanglement resource. Even so, [the choice of graph affects which purification circuits we can build](https://mingyuanwang.org/publications/graph-state-purification/#example). For example, the graphs can have different numbers of leaves, and each leaf allows bilocal gates on that vertex and its neighbor. We can search for purification circuits on a graph with more available gates, then adapt them to other states in the orbit by changing local bases.

The paper compares these circuits with entanglement pumping and nested purification protocols under gate and readout noise. The [reproduction guide](reproduction/README.md) links the results to the data and explains how to verify them independently of Julia.

## What is in this repository?

| Task | Implementation or data |
| --- | --- |
| Represent graph-basis states and inspect the graph | `GraphState`, `bipartition_sets`, `find_tail_pairs`, and `generate_state` in [src/GraphPreserving.jl](src/GraphPreserving.jl) |
| Apply homogeneous, bilocal, and Pauli operations | `Hgroup`, `Bgroup`, `Pgroup`, and `GraphGate`, with named gates `CNOT`, `CZ`, and `Phase` |
| Simulate noise, measurement, and reset | `PauliNoiseOp`, `GraphMeasure`, and `NoisyGraphMeasureNoisyReset` |
| Compare gates with QuantumClifford circuits | `toQCcircuit` and the [test suite](test/runtests.jl) |
| Explore the genetic search for purification circuits | [Search code](src/genetic_alg.jl) and [five-qubit T graph examples](examples/5T/) |
| Check circuit scores, baseline curves, and LC orbit counts | [Selected circuits and data](reproduction/data/) and [independent checks](reproduction/source_checks/) |

## Install from the repository

Use Julia 1.10 or later. The checked-in [Manifest.toml](Manifest.toml) was generated with Julia 1.12.6.

```sh
git clone https://github.com/Mingyuan1231/GraphPreserving.git
cd GraphPreserving
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=.
```

To add the package to an existing Julia environment, run `using Pkg` followed by `Pkg.add(url="https://github.com/Mingyuan1231/GraphPreserving.git")`. The example below also imports QuantumClifford directly, so add it with `Pkg.add("QuantumClifford")` if needed.

## Simulate a two-copy gate

Start with two copies of a three-qubit path. Set the middle stabilizer sign on the first copy to negative and apply a graph-preserving CNOT. The arguments `1` and `2` identify the copies.

```julia
using GraphPreserving
using QuantumClifford: apply!

adj = [0 1 0
       1 0 1
       0 1 0]

state = GraphState(adj, 2)
state.phases[2] = true
apply!(state, CNOT(1, 2))

@assert state.phases == Bool[0, 1, 0, 0, 1, 0]
```

Each block of three bits describes one copy. After the gate, the middle stabilizer sign is negative on both copies.

The simulator caches gate permutations. A two-copy permutation for an `n`-qubit graph has `4^n` entries, so the time and memory needed to build the tables grow exponentially with graph size.

## Reproduce the numerical results

Use the current `main` branch for the reproduction files, which were added after the [v0.1.1 release](https://github.com/Mingyuan1231/GraphPreserving/releases/tag/v0.1.1). With Python 3.11 or later in a fresh environment and Poppler's `pdftoppm` on your `PATH`, run the following from the repository root.

```sh
cd reproduction
python -m pip install -r requirements.txt
python reproduce.py
```

Starting from the saved circuits, the script checks 242 selected circuit instances and 4,769 baseline points against the archived values. It writes figures and tables to `reproduction/generated/` without rerunning the stochastic search.

## Tests

From the repository root, run the Julia tests to check gate permutations on small graphs, circuit conversions, measurement, and noise.

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
```

## Citation

For the method and purification results, cite the preprint.

```bibtex
@misc{wang2026graphstatepurification,
  title         = {{Efficient Graph State Purification with Factorized Graph-Preserving Operations across Local Clifford Orbits}},
  author        = {Wang, Mingyuan and Avis, Guus and Goodenough, Kenneth and Krastanov, Stefan},
  year          = {2026},
  eprint        = {2606.23809},
  archivePrefix = {arXiv},
  primaryClass  = {quant-ph},
  doi           = {10.48550/arXiv.2606.23809},
  url           = {https://arxiv.org/abs/2606.23809}
}
```

For the software, see [CITATION.cff](CITATION.cff) and the [Zenodo archive](https://doi.org/10.5281/zenodo.20777380). Record the release or Git commit you used, especially when citing the reproduction files.

## License

GraphPreserving.jl is available under the [MIT License](LICENSE).
