# Graph-state purification data and code

These files reproduce the reported circuit scores, baseline curves and graph counts in *Efficient Graph State Purification with Factorized Graph-Preserving Operations across Local Clifford Orbits*. The filenames use the preprint numbering. The numerical workflow starts from the selected circuits and runs independently of the Julia package. It does not rerun the stochastic search.

## Run from this directory

Use Python 3.11 or later and install Poppler so that `pdftoppm` is on your PATH. In a fresh Python environment, run these commands from `reproduction/`.

```sh
python -m pip install -r requirements.txt
python reproduce.py
```

The default run works offline after setup. It evaluates 242 selected circuit instances and 4,769 baseline points, checks the probabilities against the archived CSVs to an absolute tolerance of `2e-12`, and writes figures and CSVs to `generated/`. Use `--output DIRECTORY` to choose another destination. The input data stay in [data/](data/).

For a seeded Monte Carlo check of the six-input example, a fresh vector drawing and a pixel comparison of preprint Figs. 9–13, run

```sh
python reproduce.py --retest-fig10 --redraw-vector --check-pixels
```

Pixel comparisons use [RGB hashes](pixel_hashes.json) and depend on the fonts and renderer. The reference figures use Arial and Times New Roman. The optional vector redraw reads `times.ttf` and `timesi.ttf` from the Windows Fonts directory or the directory specified by `GRAPH_FONTS`. Make the fonts available to Pillow as well. The default run uses the archived vector PDF for Fig. 10.

## Data by figure and table

| Preprint | Journal manuscript | Inputs and results |
| --- | --- | --- |
| Fig. 9 | Fig. 1 | [132 five-qubit T circuits](data/fig9_points.csv), [pumping](data/fig9_pumping.csv) and [nested](data/fig9_nested.csv) baselines |
| Fig. 10 | Fig. 2 | [Six-input circuit](data/fig10_circuit.json), [gate numbering](data/fig10_gate_numbering.json), [readout tests](data/fig10_readout_validation.json) and [reported results](data/fig10_results.csv) |
| Fig. 11 | Fig. 3 | [110 four-qubit path and cycle circuits](data/fig11_points.csv), [pumping](data/fig11_pumping.csv) and [nested](data/fig11_nested.csv) baselines |
| Figs. 12–13 | Figs. S1–S2 | [Nested protocol](src/schematic_nested.py) and [alternating pumping](src/schematic_pumping.py) diagrams |
| Fig. 15 | Fig. S4 | [Ideal fidelity gains](data/fig15.csv) for the four-qubit path and five-qubit T graph. The script produces an independent SVG rendering of the curves. |
| Table V | Table S1 | [Orbit sizes and leaf counts](data/lc_orbit_leaves.csv) for 43 connected orbits on four to seven vertices |
| Table VI | Table S2 | [LC-orbit coverage](data/lcorbits_hb_coverage.csv) for two to twelve vertices and [CSS matches](data/lcorbits_css_matches.csv) |
| Tables VII–IX | Tables S3–S5 | [All 256 pairs of four-qubit graph-basis labels](data/bilocal_mapping.csv). Filtering on `accepted=1` gives the 64 postselected rows. |

## Reading the results

- `N` counts raw copies per attempt. `R_cap` is the register limit and `R_used` is the number used. `F_in` is the input fidelity and `Fin1000` is 1,000 times that value. `F_out` is the conditional output fidelity and `P_succ` is the probability of acceptance.
- The optimization grid runs from 0.700 to 0.950 in steps of 0.025. The baseline spacing is 0.001. Gate and individual readout error probabilities are both 0.01. The scatter data give exact scores for each selected circuit. The five-qubit data also include separate holdout seeds and counts.
- At each grid point the circuit selection in Figs. 1 and 3 uses the corresponding pumping success probability as a lower bound. Pumping starts with a B check. The nested protocol checks A then B at the first level and B then A at the second.
- The six-input example in Fig. 2 is a separate circuit from the Fig. 1 point at the same input fidelity and register limit. Its comparison is with the nine-input nested protocol. For the paper use `independent_node_readouts` in [the validation file](data/fig10_readout_validation.json). At input fidelity 0.8, the seeded run accepts 1,518,251 out of 10,000,000 trials, including 1,493,683 target outputs. The original `confirmation` in the circuit record and the whole-copy readout test are historical results and are excluded from the reported estimate.
- In [the bilocal mapping](data/bilocal_mapping.csv), signs are in vertex order. The first copy is kept when the second copy has positive stabilizer signs at vertices 2 and 4. The `accepted_target` column additionally requires all four output signs on the first copy to be positive.

## Independent checks

```sh
python src/check_figures.py
python source_checks/verify_gate_availability.py
python source_checks/verify_appendix.py
```

The first command evaluates the example and nested baselines at input fidelity 0.8. The second enumerates connected orbits through seven vertices and checks the archived orbit sizes and leaf counts. The third checks the paired gate mapping, acceptance flags and counts of terms in the fidelity formulas. The last two scripts also accept a path to the preprint or supplementary TeX file for a direct cross-check.

To recompute the full coverage table from [LCOrbits.jl](https://github.com/QuantumSavory/LCOrbits.jl), run the following optional calculation. It downloads the catalogue using a pinned manifest, verifies the archive checksums and can take substantially longer than the figure checks.

```sh
python -c "from pathlib import Path; Path('generated').mkdir(exist_ok=True)"
python source_checks/lcorbits_coverage.py --output generated/lcorbits_hb_coverage.csv --css-matches generated/lcorbits_css_matches.csv
```

In the coverage CSV, `orbit_*` counts all orbits containing a qualifying graph. `mer_*` uses the catalogue representative. `any_mer_*` counts orbits in which at least one minimum-edge representative qualifies. For the two MER columns in Table S2 use `any_mer_b` for leaves and `any_mer_h` for bipartiteness. The CSS columns count self-duality, double evenness and their occurrence in the same CSS basis.
