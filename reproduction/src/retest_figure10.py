"""Retest manuscript Fig. 10 by tracking physical Pauli errors on the six raw copies.

Run with Python and NumPy. The exact check uses the independent graph-label
Fourier calculation in check_figures.py. The two implementations share no
gate, noise or measurement routines.
"""
import json
from math import sqrt

import numpy as np

from check_figures import figure10


SEED = 20261120
TRIALS = 10_000_000
BATCH = 100_000
F_IN = 0.8
P_GATE = 0.01
P_READOUT = 0.01
NODES = 5
CLASS_A = 0b01101  # 1, 3, 4; X readouts for M_Z
CLASS_B = 0b10010  # 2, 5; X readouts for M_X
NEIGHBORS = (0b00010, 0b01101, 0b00010, 0b10010, 0b01000)
LEAF = 1 << 4
NEIGHBOR = 1 << 3


def fresh(rng, count):
    """Packed physical X/Z parts of a Pauli relative to a perfect graph state."""
    z = rng.integers(1, 32, size=count, dtype=np.uint8)
    z[rng.random(count) < F_IN] = 0
    return np.zeros(count, dtype=np.uint8), z


def node_noise(rng, first, second, nodes):
    for i in nodes:
        shots = np.flatnonzero(rng.random(len(first[0])) < P_GATE)
        # Four-bit encoding (X1,Z1,X2,Z2); uniform nonzero integer
        # chooses one of exactly 15 equally probable nonidentity Paulis.
        indices = rng.integers(1, 16, size=len(shots), dtype=np.uint8)
        for bit, part in enumerate((*first, *second)):
            part[shots] ^= ((indices >> bit) & 1) << i


def cnot(control, target, mask):
    target[0][:] ^= control[0] & mask
    control[1][:] ^= target[1] & mask


def cnot_layer(first, second, on_a):
    on_b = CLASS_B if on_a == CLASS_A else CLASS_A
    cnot(first, second, on_a)
    cnot(second, first, on_b)


def homogeneous(rng, index, first, second):
    if index in (3, 4):
        cnot_layer(first, second, CLASS_A)
    if index in (6, 4):
        cnot_layer(first, second, CLASS_B)
    # H4 is one named DCX block even though two CNOTs implement its ideal map.
    node_noise(rng, first, second, range(NODES))


def bilocal(rng, index, first, second):
    # SHS on the leaf and S on its neighbor, on the copy named in Table II.
    selected = first if index == 7 else second
    selected[0][:] ^= selected[1] & LEAF
    selected[1][:] ^= selected[0] & NEIGHBOR
    # XCX on vertex 5, CZ on vertex 4.
    first[0][:] ^= second[1] & LEAF
    second[0][:] ^= first[1] & LEAF
    first[1][:] ^= second[0] & NEIGHBOR
    second[1][:] ^= first[0] & NEIGHBOR
    node_noise(rng, first, second, (4, 3))


def graph_label(frame):
    x, z = frame
    label = z.copy()
    for i, neighbors in enumerate(NEIGHBORS):
        label ^= ((x >> i) & 1) * neighbors
    return label


def passes(rng, copy, checked, flip_copy_decision):
    syndrome = graph_label(copy)
    if flip_copy_decision:
        ideal_pass = (syndrome & checked) == 0
        return ideal_pass ^ (rng.random(len(syndrome)) < P_READOUT)
    for i, neighbors in enumerate(NEIGHBORS):
        # The same mistaken Z readout flips all adjacent checked syndromes.
        contribution = (1 << i) if checked & (1 << i) else neighbors
        syndrome[rng.random(len(syndrome)) < P_READOUT] ^= contribution
    return (syndrome & checked) == 0


def simulate(seed, flip_copy_decision):
    rng = np.random.default_rng(seed)
    through_step7 = accepted = target = 0
    for start in range(0, TRIALS, BATCH):
        count = min(BATCH, TRIALS - start)
        c1, c2, c3, c4, c5 = (fresh(rng, count) for _ in range(5))
        homogeneous(rng, 4, c2, c4)
        bilocal(rng, 7, c5, c4)
        homogeneous(rng, 4, c2, c1)
        homogeneous(rng, 6, c2, c3)
        homogeneous(rng, 3, c2, c5)
        homogeneous(rng, 3, c5, c4)
        ok = passes(rng, c4, CLASS_B, flip_copy_decision)
        through_step7 += int(ok.sum())
        # Retaining the pass mask allows vectorized execution of all shots.
        # Only shots that pass step 7 can enter the final success count.
        c4 = fresh(rng, count)
        homogeneous(rng, 4, c2, c4)
        bilocal(rng, 6, c5, c3)
        for copy, checked in ((c2, CLASS_A), (c3, CLASS_A), (c4, CLASS_B), (c5, CLASS_A)):
            ok &= passes(rng, copy, checked, flip_copy_decision)
        accepted += int(ok.sum())
        target += int((ok & (graph_label(c1) == 0)).sum())
    return through_step7, accepted, target


def wilson(successes, attempts):
    z = 1.959963984540054
    rate = successes / attempts
    denominator = 1 + z * z / attempts
    middle = (rate + z * z / (2 * attempts)) / denominator
    radius = z * sqrt(rate * (1 - rate) / attempts + z*z / (4 * attempts**2)) / denominator
    return [middle - radius, middle + radius]


def retest(seed, flip_copy_decision):
    passed7, n_acc, n_target = simulate(seed, flip_copy_decision)
    exact_fidelity, exact_success = figure10(flip_copy_decision=flip_copy_decision)
    return {
        "seed": seed, "trials": TRIALS, "batch": BATCH,
        "input_fidelity": F_IN, "per_gate_error": P_GATE,
        "readout_flip_probability": P_READOUT, "passed_step7": passed7,
        "accepted": n_acc, "accepted_target": n_target,
        "P_success": n_acc / TRIALS, "P_success_95pct_Wilson": wilson(n_acc, TRIALS),
        "F_out": n_target / n_acc, "F_out_95pct_Wilson": wilson(n_target, n_acc),
        "exact_P_success": exact_success, "exact_F_out": exact_fidelity,
    }


if __name__ == "__main__":
    results = {
        "independent_node_readouts": retest(SEED, False),
        "one_pass_fail_bit_per_measured_copy": retest(SEED + 1, True),
    }
    print(json.dumps(results, indent=2))
