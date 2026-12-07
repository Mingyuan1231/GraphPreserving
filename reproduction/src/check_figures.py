"""Reconstruct Figs. 9–11 at F=0.8 using only the manuscript. Requires NumPy.

Nested reference: propagate unnormalized distributions on pairs of graph labels.
Fig. 10: compute the joint distribution at zero of the linear parity checks
and the retained label via its binary Fourier characters. Neither method samples.
All noise rates below are per physical gate location or individual readout.
"""
import numpy as np


F = 0.8
P = 0.01
ETA = 0.01
T_EDGES = [(1, 2), (2, 3), (2, 4), (4, 5)]
PATH_EDGES = [(1, 2), (2, 3), (3, 4)]


def masks(n, edges, class_a):
    neighbors = [0] * n
    for i, j in edges:
        neighbors[i - 1] |= 1 << (j - 1)
        neighbors[j - 1] |= 1 << (i - 1)
    mask_a = sum(1 << (i - 1) for i in class_a)
    return neighbors, mask_a, ((1 << n) - 1) ^ mask_a


def nested(n, edges, class_a):
    neighbors, mask_a, mask_b = masks(n, edges, class_a)
    dim = 1 << n
    labels = np.arange(dim)
    first, second = np.indices((dim, dim))
    # X, Y, Z on i change the graph label by its neighborhood, that
    # neighborhood XOR i, or i respectively (Appendix F).
    errors = [[0, nb, nb ^ (1 << i), 1 << i] for i, nb in enumerate(neighbors)]

    def readout_acceptance(checked):
        syndrome_noise = np.zeros(dim)
        for flips in range(dim):
            syndrome = 0
            for i, nb in enumerate(neighbors):
                if checked & (1 << i):
                    parity = (flips & ((1 << i) | nb)).bit_count() % 2
                    syndrome |= parity << i
            weight = flips.bit_count()
            syndrome_noise[syndrome] += ETA**weight * (1 - ETA)**(n - weight)
        return syndrome_noise[labels & checked]

    def check_round(retained, fresh, control_mask, checked):
        joint = np.zeros((dim, dim))
        joint[first ^ (second & control_mask), second ^ (first & checked)] = np.outer(retained, fresh)
        for shifts in errors:
            noisy = (1 - P) * joint
            for a, da in enumerate(shifts):
                for b, db in enumerate(shifts):
                    if a or b:
                        noisy += (P / 15) * joint[np.ix_(labels ^ da, labels ^ db)]
            joint = noisy
        return joint @ readout_acceptance(checked)

    def cell(population):
        mid = check_round(population, population, mask_a, mask_b)
        return check_round(mid, population, mask_b, mask_a)

    initial = np.full(dim, (1 - F) / (dim - 1))
    initial[0] = F
    # Unnormalized cell outputs automatically include the success weights
    # of the three independent child cells used at the upper level.
    out = cell(cell(initial))
    return out[0] / out.sum(), out.sum()


def figure10(*, flip_copy_decision=False):
    n = 5
    dim = 1 << n
    neighbors, mask_a, mask_b = masks(n, T_EDGES, [1, 3, 4])
    population_character = F - (1 - F) / (dim - 1)
    weights = np.array([v.bit_count() for v in range(dim)])
    parity = weights % 2
    # Raw input 6 occupies register 4 after the first measurement.
    gates = [
        ("H", 4, 2, 4), ("B", 7, 5, 4), ("H", 4, 2, 1),
        ("H", 6, 2, 3), ("H", 3, 2, 5), ("H", 3, 5, 4),
        ("M", mask_b, 4), ("H", 4, 2, 6), ("B", 6, 5, 3),
        ("M", mask_a, 2), ("M", mask_a, 3), ("M", mask_b, 6),
        ("M", mask_a, 5),
    ]

    def all_zero_probability(include_output):
        # For a k-bit random vector Y, Pr(Y=0) is the mean of
        # E[(-1)^(t.Y)] over all 2^k binary characters t.
        used = n if include_output else 0
        nchecks = sum(g[1].bit_count() for g in gates if g[0] == "M")
        freq = np.arange(1 << (nchecks + used), dtype=np.uint32)
        chars = [np.zeros(len(freq), np.uint8) for _ in range(7)]
        if include_output:
            chars[1] = (freq & (dim - 1)).astype(np.uint8)
        coeff = np.ones(len(freq))
        for gate in reversed(gates):
            kind, index, copy, *other = gate
            if kind == "M":
                mask = index
                measured = np.zeros(len(freq), np.uint8)
                for i in range(n):
                    if mask & (1 << i):
                        measured |= (((freq >> used) & 1) << i).astype(np.uint8)
                        used += 1
                chars[copy] ^= measured
                if flip_copy_decision:
                    # A single classical bit reports whether this copy passed.
                    # Its noisy acceptance function is ETA + (1-2*ETA)*[s=0].
                    # With an overall 2^-m in the Fourier sum, the constant ETA
                    # contributes 2^m*ETA only to the zero character.
                    coeff *= 1 - 2 * ETA + (measured == 0) * (2**mask.bit_count() * ETA)
                    continue
                readouts = measured.copy()
                for i, nb in enumerate(neighbors):
                    if not (mask & (1 << i)):
                        readouts |= (parity[measured & nb] << i).astype(np.uint8)
                coeff *= (1 - 2 * ETA)**weights[readouts]
                continue

            partner = other[0]
            u, v = chars[copy], chars[partner]
            for i in (range(n) if kind == "H" else [4, 3]):
                active = ((u | v) & (1 << i)) != 0
                active |= (parity[u & neighbors[i]] | parity[v & neighbors[i]]) != 0
                # Two-qubit Pauli channel with total nonidentity weight P.
                coeff *= np.where(active, 1 - 16 * P / 15, 1)
            # Transpose the gate's binary label map to pull the character back.
            if kind == "B":
                # Both B gates use leaf 5 and neighbor 4.
                uj, vj = (u >> 3) & 1, (v >> 3) & 1
                chars[copy] = u ^ ((vj ^ (uj if index == 7 else 0)) << 4)
                chars[partner] = v ^ ((uj ^ (vj if index == 6 else 0)) << 4)
            elif index == 3:
                chars[copy], chars[partner] = u ^ (v & mask_b), v ^ (u & mask_a)
            elif index == 6:
                chars[copy], chars[partner] = u ^ (v & mask_a), v ^ (u & mask_b)
            else:
                assert index == 4
                chars[copy], chars[partner] = v ^ (u & mask_a), u ^ (v & mask_b)
        assert used == nchecks + int(include_output) * n
        for char in chars[1:]:
            coeff *= np.where(char != 0, population_character, 1)
        return coeff.mean()

    ps = all_zero_probability(False)
    return all_zero_probability(True) / ps, ps


if __name__ == "__main__":
    cases = {
        "Fig. 9, nested T": nested(5, T_EDGES, [1, 3, 4]),
        "Fig. 10, optimized T": figure10(),
        "Fig. 11, nested path": nested(4, PATH_EDGES, [1, 3]),
        "Fig. 11, nested cycle": nested(4, PATH_EDGES + [(4, 1)], [1, 3]),
    }
    print("Circuit                         F_out       P_succ")
    for name, (fout, psucc) in cases.items():
        print(f"{name:28s}  {fout:.8f}  {psucc:.8f}")
