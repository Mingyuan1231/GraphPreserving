import re
from functools import reduce
from operator import or_
import numpy as np
from four_model import A, B, ETA, FS, GRAPHS, P, xor_subset


def signatures(name, n, circuit):
    """Propagate parity and output observables backwards to every independent noise source."""
    neighbors = GRAPHS[name]
    tokens = circuit.split()
    checks = 2*(n-1)
    wires = [[1 << (checks+i) for i in range(4)]] + [[0]*4 for _ in range(4)]
    sources = []
    raw_count = 0
    offset = checks
    for pos in reversed(range(len(tokens))):
        token = tokens[pos]
        kind = token[0]
        numbers = [int(v) for v in re.findall(r'\d+', token)]
        if kind == 'M':
            slot = numbers[0]-1
            assert 1 <= slot < 5
            if pos < len(tokens)-4:
                sources.append((wires[slot], 'raw'))
                raw_count += 1
            else:
                assert wires[slot] == [0]*4
            offset -= 2
            color = B if token[1]=='X' else A
            checked = [s for s in range(4) if color & (1<<s)]
            wire = [0]*4
            for i,site in enumerate(checked):
                wire[site] = 1 << (offset+i)
            wires[slot] = wire
            for s in range(4):
                sources.append(([wire[s] if s in checked else xor_subset(wire,neighbors[s])], 'read'))
            continue
        k, a, b = numbers[0], numbers[1]-1, numbers[2]-1
        u, v = wires[a], wires[b]
        assert 0<=a<5 and 0<=b<5 and a!=b
        if kind=='B':
            leaf = numbers[3]-1
            assert neighbors[leaf].bit_count()==1
            support = neighbors[leaf].bit_length()-1
            sites = (leaf,support)
        else:
            sites = range(4)
        for s in sites:
            sources.append(([u[s],xor_subset(u,neighbors[s]),v[s],xor_subset(v,neighbors[s])], 'gate'))
        if kind=='H':
            hu,hv,gu,gv = ((15,0,0,15),(0,15,15,0),(15,A,B,15),
                            (A,15,15,B),(B,15,15,A),(15,B,A,15))[k-1]
            for s in range(4):
                x,y = u[s],v[s]
                bit = 1<<s
                u[s] = (x if bit&hu else 0) ^ (y if bit&gu else 0)
                v[s] = (x if bit&hv else 0) ^ (y if bit&gv else 0)
        else:
            if k in (3,4,7,8): u[leaf] ^= u[support]
            if k in (2,4,6,8): v[leaf] ^= v[support]
            if k>=5:
                u[leaf] ^= v[support]
                v[leaf] ^= u[support]
    assert offset==0 and raw_count+5==n
    sources.extend((wire,'raw') for wire in wires)
    return sources,checks


def zero_curve(sources, dimensions, fidelities=FS):
    """Variable elimination of binary Fourier coordinates, batched over input fidelities."""
    attenuation = {'raw': (16*fidelities-1)/15, 'read': 1-2*ETA, 'gate': 1-16*P/15}
    factors = {}
    for images,kind in sources:
        mask = reduce(or_,images) & ((1<<dimensions)-1)
        if not mask:
            continue
        axes = tuple(i for i in range(dimensions) if mask & (1<<i))
        shape = (2,)*len(axes)
        hit = np.zeros(shape,dtype=bool)
        for image in images:
            parity = False
            for j,bit in enumerate(axes):
                if image & (1<<bit):
                    parity = np.logical_xor(parity, np.array([False,True]).reshape((1,)*j+(2,)+(1,)*(len(axes)-j-1)))
            hit |= parity
        value = np.where(hit[...,None], attenuation[kind], 1.)
        factors[axes] = factors[axes]*value if axes in factors else value
    constant = np.ones(len(fidelities))
    while factors:
        neighbors = {}
        for axes in factors:
            for bit in axes:
                neighbors.setdefault(bit,set()).update(axes)
        bit = min(neighbors, key=lambda b:(len(neighbors[b]),b))
        union = tuple(sorted(neighbors[bit]))
        product = 1.
        for axes in [axes for axes in factors if bit in axes]:
            term = factors.pop(axes)
            product = product * term.reshape(tuple(2 if i in axes else 1 for i in union)+(-1,))
        reduced = product.mean(axis=union.index(bit))
        remaining = tuple(i for i in union if i!=bit)
        if remaining:
            factors[remaining] = factors[remaining]*reduced if remaining in factors else reduced
        else:
            constant *= reduced
    return constant


def exact(name,n,circuit,fidelities=FS):
    sources,bits = signatures(name,n,circuit)
    success = zero_curve(sources,bits,fidelities)
    return zero_curve(sources,bits+4,fidelities)/success,success
