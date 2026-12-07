import numpy as np
from PIL import Image, ImageDraw
from four_model import P, ETA, raw_distribution, color_check_kernels
import plot11 as plot
INPUTS=range(700,951)
COUNTS=range(5,10)


def pumping(graph, fidelities, p=P, eta=ETA):
    checks = color_check_kernels(graph, p, eta)
    raw = raw_distribution(fidelities)
    retained = raw
    curves = {}
    for n in range(2, COUNTS.stop):
        # Keep unnormalized weights: their sum includes every previous acceptance.
        retained = np.einsum('kij,fi,fj->fk', checks[(n - 2) % 2], retained, raw)
        if n in COUNTS:
            accepted = retained.sum(axis=1)
            curves[n] = np.stack((retained[:, 0] / accepted, accepted))
    return curves


def render(rows, baseline, result, out):
    # The two independently evaluated graphs agree on the whole dense grid.
    curves = {n: {'F_out': dict(zip(INPUTS, f)), 'P_succ': dict(zip(INPUTS, p))}
              for n, (f, p) in result['path'].items()}
    plot.g.INK = plot.BLACK
    plot.g.im = Image.new('RGB', (4800, 1595), 'white')
    plot.g.draw = ImageDraw.Draw(plot.g.im)
    plot.panel(136, 998, 'F_out', rows, baseline, fit_inset=True, pumping=curves)
    plot.panel(1351, 2215, 'P_succ', rows, baseline, pumping=curves)
    plot.g.im.save(out, dpi=(300, 300), optimize=True)
