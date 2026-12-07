import numpy as np
from PIL import Image, ImageDraw
import plot9 as plot
from five_model import A, B, recurrence_transitions
COUNTS=range(4,10)
P2=ETA=.01


def pumping(fs, p2=P2, eta=ETA):
    transitions = recurrence_transitions(p2, eta)
    raw = np.repeat(((1-fs)/31)[:, None], 32, axis=1)
    raw[:, 0] = fs
    weights = raw
    curves = {}
    for n in range(2, COUNTS.stop):
        # N=2 performs the first H3/MX (B-color) check. Supply a new raw copy every round.
        color = B if n % 2 == 0 else A
        weights = np.einsum('kij,fi,fj->fk', transitions[color], weights, raw)
        if n in COUNTS:
            success = weights.sum(axis=1)
            curves[n] = {'F_in': fs, 'P_succ': success, 'F_out': weights[:, 0]/success}
    return curves


def draw_figure(rows, nested, curves, out):
    g = plot.graphics
    g.INK = plot.BLACK
    g.im = Image.new('RGB', (4800, 1595), 'white')
    g.draw = ImageDraw.Draw(g.im)
    plot.panel('a', (136,56,1004,700), 'F_out', (.86,1.0), [i/100 for i in range(86,101,2)],
               rows,nested,inset=True,pumping=curves)
    plot.panel('b', (1351,56,2212,700), 'P_succ', (0,.85), [i/10 for i in range(9)],
               rows,nested,pumping=curves)
    g.im.save(out, dpi=(300,300), optimize=True)
    print(out)
