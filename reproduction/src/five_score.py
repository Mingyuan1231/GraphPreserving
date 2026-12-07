from functools import reduce
from operator import or_
import numpy as np
from five_model import noise_signatures, propagate


def zero_probability(sources, dimensions):
    """Average the product of characteristic functions over independent Fourier bits."""
    factors = []
    for images, attenuation in sources:
        mask = reduce(or_, images, 0) & ((1 << dimensions) - 1)
        axes = tuple(i for i in range(dimensions) if mask & (1 << i))
        if not axes:
            continue
        shape = (2,) * len(axes)
        hit = np.zeros(shape, dtype=bool)
        for image in images:
            parity = False
            for j, bit in enumerate(axes):
                if image & (1 << bit):
                    axis_shape = [1] * len(axes)
                    axis_shape[j] = 2
                    parity = np.logical_xor(parity, np.array([False, True]).reshape(axis_shape))
            hit |= parity
        factors.append((axes, np.where(hit, attenuation, 1.0)))

    constant = 1.0
    while factors:
        neighbors = {}
        for axes, _ in factors:
            for bit in axes:
                neighbors.setdefault(bit, set()).update(axes)
        bit = min(neighbors, key=lambda i: (len(neighbors[i]), i))
        union = tuple(sorted(neighbors[bit]))
        product = np.ones((2,) * len(union))
        remaining = []
        for axes, factor in factors:
            if bit in axes:
                product *= factor.reshape(tuple(2 if i in axes else 1 for i in union))
            else:
                remaining.append((axes, factor))
        reduced = product.mean(axis=union.index(bit))
        if len(union) == 1:
            constant *= float(reduced)
        else:
            remaining.append((tuple(i for i in union if i != bit), reduced))
        factors = remaining
    return constant


def exact_winner(ops, n, r, f):
    _, checked = propagate(ops, n, r, [0] * n)
    sources = list(noise_signatures(ops, n, r, f))
    p = zero_probability(sources, checked)
    joint = zero_probability(sources, checked + 5)
    return joint / p, p
