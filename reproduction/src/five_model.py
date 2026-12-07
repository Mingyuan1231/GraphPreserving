"""Five-qubit T graph under node-local gate and readout errors."""
import re
import numpy as np

LABELS = np.arange(32)
A, B = 13, 18
NEIGHBORS = [2, 13, 2, 18, 8]
SUPPORT = {1: 2, 3: 2, 5: 4}


def parse(text):
    m = re.fullmatch(r'(MX|MZ)\((\d+)\)', text)
    if m:
        return m[1], int(m[2])-1
    m = re.fullmatch(r'([HB])(\d+)\((\d+),(\d+)(?:;(\d+))?\)', text)
    if m is None:
        raise ValueError(text)
    kind, gate, a, b, leaf = m.groups()
    return kind, int(gate), int(a)-1, int(b)-1, int(leaf or 0)


def check_shape(ops, n, r):
    checks = [op for op in ops if op[0].startswith('M')]
    assert len(checks) == n-1
    assert all(op[0].startswith('M') for op in ops[-(r-1):])
    assert sorted(op[1] for op in ops[-(r-1):]) == list(range(1, r))
    assert all(1 <= op[1] < r for op in checks)
    for op in ops:
        if op[0] in ('H', 'B'):
            tag, k, a, b, leaf = op
            assert 0 <= a < r and 0 <= b < r and a != b
            assert 1 <= k <= (6 if tag=='H' else 8)
            assert tag != 'B' or leaf in SUPPORT


def transversal_noise(p):
    # Distribution of the paired Pauli label shifts after the five node-local gates.
    noise = np.zeros((32, 32))
    noise[0, 0] = 1
    for i, nb in enumerate(NEIGHBORS):
        shifts = [0, 1<<i, nb, (1<<i)^nb]
        updated = (1-p)*noise
        for a, da in enumerate(shifts):
            for b, db in enumerate(shifts):
                if a or b:
                    updated += (p/15)*noise[np.ix_(LABELS^da, LABELS^db)]
        noise = updated
    return noise


def readout_weights(color, eta):
    read = np.zeros(32)
    for pattern in range(32):
        syndrome = 0
        for i, nb in enumerate(NEIGHBORS):
            if pattern & (1<<i):
                syndrome ^= (1<<i) if color & (1<<i) else nb&color
        w = pattern.bit_count()
        read[syndrome] += eta**w * (1-eta)**(5-w)
    return read


def recurrence_transitions(p=.01, eta=.01):
    noise = transversal_noise(p)
    transition = {}
    for color in (B, A):
        read = readout_weights(color, eta)
        accepted_noise = noise @ read[(LABELS[:,None]^LABELS[None,:]) & color]
        x, y = LABELS[:,None], LABELS[None,:]
        kept, tested = x^(y&(31^color)), y^(x&color)
        transition[color] = accepted_noise[LABELS[:,None,None]^kept, tested]
    return transition


def nested(fs, p=.01, eta=.01, *, first_order=(B, A), second_order=(B, A)):
    transition = recurrence_transitions(p, eta)
    def cell(dist, order):
        retained = dist
        success = np.ones(len(dist))
        for color in order:
            unnormalized = np.einsum('kij,ai,aj->ak', transition[color], retained, dist)
            conditional = unnormalized.sum(axis=1)
            retained = unnormalized / conditional[:,None]
            success *= conditional
        return retained, success
    raw = np.repeat(((1-fs)/31)[:,None],32,axis=1)
    raw[:,0] = fs
    first, s1 = cell(raw, first_order)
    final, s2 = cell(first, second_order)
    return s1, s2, final[:,0], s1**3*s2


def propagate(ops, n, r, raw_shifts, gate_pos=-1, pair=(0,0), read_pos=-1, flip=0):
    """Scalar linear propagation independent of the search's SIMD implementation."""
    raw_iter=iter(raw_shifts)
    labels=[next(raw_iter) for _ in range(r)]
    observed=0
    bits=0
    for pos,op in enumerate(ops):
        if op[0] in ('MX','MZ'):
            color = B if op[0]=='MX' else A
            value = labels[op[1]] ^ (flip if pos==read_pos else 0)
            for i in range(5):
                if color & (1<<i):
                    observed |= ((value>>i)&1)<<bits
                    bits+=1
            if pos<len(ops)-r+1:
                labels[op[1]]=next(raw_iter)
            continue
        kind, idx, a, b, leaf = op
        u,v=labels[a],labels[b]
        if kind=='H':
            # Compose elementary opposite-orientation CNOTs.
            def cnot(x,y,forward):
                mx,my=(A,B) if forward else (B,A)
                return x^(y&mx),y^(x&my)
            if idx==2: u,v=v,u
            elif idx==3: u,v=cnot(u,v,True)
            elif idx==6: u,v=cnot(u,v,False)
            elif idx==4: u,v=cnot(*cnot(u,v,True),False)
            elif idx==5: u,v=cnot(*cnot(u,v,False),True)
        else:
            j=SUPPORT[leaf]-1
            ul,vl=(u>>(leaf-1))&1,(v>>(leaf-1))&1
            if idx in (3,4,7,8): u ^= ul<<j
            if idx in (2,4,6,8): v ^= vl<<j
            if idx>=5: u ^= vl<<j; v ^= ul<<j
        labels[a]=u^(pair[0] if pos==gate_pos else 0)
        labels[b]=v^(pair[1] if pos==gate_pos else 0)
    return observed | (labels[0]<<bits), bits


def noise_signatures(ops,n,r,f):
    """Images of each independent noise source in the checked and output bits."""
    zero=[0]*n
    for k in range(n):
        images=[]
        for i in range(5):
            raw=zero.copy();raw[k]=1<<i
            images.append(propagate(ops,n,r,raw)[0])
        yield images,f-(1-f)/31
    for pos,op in enumerate(ops):
        if op[0] in ('MX','MZ'):
            col=B if op[0]=='MX' else A
            for i,nb in enumerate(NEIGHBORS):
                off=(1<<i) if col&(1<<i) else nb&col
                yield [propagate(ops,n,r,zero,read_pos=pos,flip=off)[0]],.98
        else:
            sites=range(5) if op[0]=='H' else [op[4]-1,SUPPORT[op[4]]-1]
            for i in sites:
                nb=NEIGHBORS[i]
                images=[propagate(ops,n,r,zero,gate_pos=pos,pair=delta)[0]
                        for delta in [(1<<i,0),(nb,0),(0,1<<i),(0,nb)]]
                yield images,1-16*.01/15
