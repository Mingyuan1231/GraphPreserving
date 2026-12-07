import numpy as np
GRAPHS = {'path': (2,5,10,4), 'cycle': (10,5,10,5)}
A, B = 5, 10
P = ETA = .01
FS = np.arange(700,951,25)/1000


def xor_subset(values, mask):
    result = 0
    for site, value in enumerate(values):
        if mask & (1 << site):
            result ^= value
    return result


def color_check_kernels(name, p=P, eta=ETA):
    """Return acceptance-weighted label transitions for H3/MX and H6/MZ, in order."""
    neighbors = GRAPHS[name]
    labels = np.arange(16)
    noise = np.zeros((16, 16))
    noise[0, 0] = 1
    for site, nb in enumerate(neighbors):
        shifts = (0, 1 << site, nb, nb ^ (1 << site))
        updated = (1-p)*noise
        for i, a in enumerate(shifts):
            for j, b in enumerate(shifts):
                if i or j:
                    updated += (p/15)*noise[np.ix_(labels^a, labels^b)]
        noise = updated
    kernels = []
    for color in (B, A):
        read = np.zeros(16)
        physical = [1<<s if color & (1<<s) else (nb & color) for s,nb in enumerate(neighbors)]
        for pattern in range(16):
            weight = pattern.bit_count()
            read[xor_subset(physical,pattern)] += eta**weight * (1-eta)**(4-weight)
        accept = noise @ read[(labels[:,None]^labels) & color]
        u,v = labels[:,None], labels[None,:]
        kernels.append(accept[labels[:,None,None] ^ u ^ (v & (15^color)), v ^ (u & color)])
    return kernels


def raw_distribution(fs):
    raw = np.repeat(((1-fs)/15)[:,None], 16, axis=1)
    raw[:,0] = fs
    return raw
