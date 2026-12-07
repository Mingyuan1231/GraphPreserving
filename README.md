# GraphPreserving

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20777380.svg)](https://doi.org/10.5281/zenodo.20777380)

GraphPreserving is a Julia package for representing and simulating graph-preserving operations on graph states. It builds on [QuantumClifford.jl](https://github.com/QuantumSavory/QuantumClifford.jl) and [Graphs.jl](https://github.com/JuliaGraphs/Graphs.jl).

This repository is a research library under active development.

## Reproducing the paper

The [reproduction directory](reproduction/) contains the data, selected circuits, and Python scripts for *Efficient Graph State Purification with Factorized Graph-Preserving Operations across Local Clifford Orbits*. Its [guide](reproduction/README.md) maps figure and table numbers between the preprint and journal manuscript and explains how to verify the numerical results independently of the Julia package.

## Installation

From Julia, install the GitHub repository with:

```julia
using Pkg
Pkg.add(url="https://github.com/Mingyuan1231/GraphPreserving")
```

For local development:

```julia
using Pkg
Pkg.activate(".")
Pkg.instantiate()
Pkg.test()
```

## Usage

```julia
using GraphPreserving
using QuantumClifford

adj = [
    0 1 0
    1 0 1
    0 1 0
]

state = GraphState(adj, 2)
gate = CNOT(1, 2)
apply!(state, gate)
```

## Main APIs

- `GraphState`: graph-state representation with tracked phase bits.
- `Hgroup`, `Bgroup`, `Pgroup`, `GraphGate`: graph-preserving operation types.
- `CNOT`, `CZ`, `Phase`: named graph operation wrappers.
- `GraphMeasure`, `NoisyGraphMeasureNoisyReset`: measurement and noisy reset helpers.
- `toQCcircuit`: conversion to QuantumClifford operations.
- `bipartition_sets`, `find_tail_pairs`, `generate_state`: graph-state helper utilities.

## Tests

The test suite exhaustively checks small graph states and gate permutations against QuantumClifford conversions where possible:

```julia
using Pkg
Pkg.test()
```

## Citation

Citation metadata is available in [`CITATION.cff`](CITATION.cff).

Archived releases are available from Zenodo under the concept DOI
[`10.5281/zenodo.20777380`](https://doi.org/10.5281/zenodo.20777380).

## License

GraphPreserving is available under the [MIT License](LICENSE).
