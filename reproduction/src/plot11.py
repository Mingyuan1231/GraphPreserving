"""Render the success-constrained four-qubit results in the manuscript's Fig. 11 layout."""
import argparse
import csv
from math import ceil, floor, hypot
from pathlib import Path

from PIL import Image, ImageDraw

from markers import COLORS, INPUTS, draw_matched_fidelities, g
from plot9 import label, outline, vertical_label


ROOT = Path(__file__).resolve().parent
BLACK = '#000000'
GRID = '#e6e6e6'
PUMP_COLOR = '#79588e'


def legend(left, show_nested, show_pumping=False):
    height = 446 if show_nested else 356
    if show_pumping:
        height += 77
    top, right = 378 - height // 2, left + 166
    bottom = top + height
    outline((left, top, right, bottom), .95)
    middle = (left + right) / 2
    label(middle, top + 32, 'Shape', 26, bold=True)
    for n in range(5, 10):
        y = top + 69 + (n - 5) * 36
        g.marker(left + 43, y, n - 1, BLACK, 5.1)
        label(left + 62, y, f'N={n}', 25, 'lm')
    label(middle, top + 252, 'Color', 26, bold=True)
    for graph, name, y in [('path', 'MER', top + 291), ('cycle', 'non-MER', top + 329)]:
        g.marker(left + 28, y, 4, COLORS[graph], 5.0)
        label(left + 47, y, name, 24, 'lm')
    if not show_nested:
        return
    g.segment(left + 10, top + 356, right - 10, top + 356, '#bcbcbc', 1)
    label(middle, top + 381, '2 Level Nested', 22, bold=True)
    sample = [(left + 27, top + 419), (left + 60, top + 419)]
    nested_line(sample, sample)
    label(left + 71, top + 419, 'N=9', 23, 'lm')
    if show_pumping:
        g.segment(left + 10, top + 443, right - 10, top + 443, '#bcbcbc', 1)
        label(middle, top + 470, 'Pumping', 24, bold=True)
        g.segment(left + 23, top + 501, left + 65, top + 501, PUMP_COLOR, 2)
        g.marker(left + 44, top + 501, 4, PUMP_COLOR, 5.1, filled=False)
        label(left + 75, top + 501, 'R=2', 23, 'lm')


def nested_line(mer, cycle):
    # Distinguish identical traces with alternating dashes along the shared geometry.
    # Each individual graph uses its own exact baseline coordinates.
    g.dashed(mer, 10, 20, COLORS['path'], 3.0)
    shift = 15
    travelled = 0.
    for i, ((x0, y0), (x1, y1)) in enumerate(zip(cycle, cycle[1:])):
        length = hypot(x1 - x0, y1 - y0)
        if travelled + length > shift:
            t = (shift - travelled) / length
            start = (x0 + t * (x1 - x0), y0 + t * (y1 - y0))
            g.dashed([start, *cycle[i + 1:]], 10, 20, COLORS['cycle'], 3.0)
            break
        travelled += length


def fidelity_inset(rows, x, y, fit_inset=False):
    xmin, xmax = .888, .962
    ymin, ymax = .98625, .98910
    left, top, right, bottom = 510, 467, 978, 684
    high = [r for r in rows if int(r['Fin1000']) >= 900]
    ticks = (.9865, .9870, .9875, .9880, .9885, .9890)
    if fit_inset:
        values = [float(r['F_out']) for r in high]
        span = max(values) - min(values)
        step = next(s for s in (.00025, .0005, .001, .002, .005, .01, .02, .05, .1, .2) if span <= 5 * s)
        first, last = floor(min(values) / step), ceil(max(values) / step)
        ticks = [i * step for i in range(first, last + 1)]
        ymin, ymax = ticks[0] - .15 * step, ticks[-1] + .15 * step
    assert len(high) == 30 and all(ymin < float(r['F_out']) < ymax for r in high)
    # Allow for marker size at the main axis scale when outlining the selected points.
    selected = (x(xmin), y(ymax) - 5, x(xmax), y(ymin) + 5)
    g.draw.rectangle((g.xy(selected[:2]), g.xy(selected[2:])), outline='#888888', width=g.S)
    g.segment(selected[2], selected[3], right, top, '#999999', .9)
    g.draw.rectangle((g.xy((left, top)), g.xy((right, bottom))), fill='white',
                     outline='#888888', width=g.S)
    x0, y0, x1, y1 = left + 66, top + 12, right - 12, bottom - 34

    def ix(f):
        return x0 + (x1 - x0) * (f - xmin) / (xmax - xmin)

    def iy(f):
        return y1 - (y1 - y0) * (f - ymin) / (ymax - ymin)

    for f in (.900, .925, .950):
        g.segment(ix(f), y0, ix(f), y1, GRID)
        label(ix(f), y1 + 7, f'{f:.3f}', 20, 'mt')
    for f in ticks:
        g.segment(x0, iy(f), x1, iy(f), GRID)
        label(x0 - 6, iy(f), f'{f:.4f}', 18, 'rm')
    g.segment(x0, y0, x0, y1, BLACK)
    g.segment(x0, y1, x1, y1, BLACK)
    draw_matched_fidelities(high, ix, iy, 4.3, connect_pairs=False, mark_partial_coupling=False)


def pumping_lines(curves, x, y, quantity):
    width = 1.7 if quantity == 'F_out' else 1.15
    for curve in curves.values():
        positions = [(x(k / 1000), y(value)) for k, value in curve[quantity].items()]
        g.draw.line([g.xy(point) for point in positions], fill=PUMP_COLOR, width=round(width * g.S))


def pumping_markers(curves, x, y, quantity):
    fidelity = quantity == 'F_out'
    for n, curve in curves.items():
        # Stagger markers along the overlapping fidelity curves; align success markers to each tick.
        marks = range(712 + 25 * (n - 5), 951, 125) if fidelity else INPUTS
        for k in marks:
            g.marker(x(k / 1000), y(curve[quantity][k]), n - 1, PUMP_COLOR,
                     5.0 if fidelity else 4.5, filled=False)


def panel(left, right, quantity, rows, baseline, *, fit_inset=False, pumping=None):
    top, bottom = 56, 700
    fidelity = quantity == 'F_out'
    show_nested = baseline is not None
    if fidelity and not show_nested:
        ticks = [i / 1000 for i in range(965, 991, 5)]
        tick_format = '.3f'
    elif fidelity:
        ticks = [i / 100 for i in range(86, 101, 2)]
        tick_format = '.2f'
    else:
        ticks = [i / 10 for i in range(8 if show_nested else 7)]
        tick_format = 'g'
    lo, hi = ticks[0], ticks[-1]

    def x(f):
        return left + (right - left) * (f - .68) / .29

    def y(f):
        return bottom - (bottom - top) * (f - lo) / (hi - lo)

    label(left - 9, 21, '(a)' if fidelity else '(b)', 32, 'lm', bold=True)
    for k in INPUTS:
        f = k / 1000
        g.segment(x(f), top, x(f), bottom, GRID, .85)
        g.segment(x(f), bottom, x(f), bottom + 8, BLACK, 1.4)
        label(x(f), bottom + 17, f'{f:g}', 25, 'mt')
    for f in ticks:
        g.segment(left, y(f), right, y(f), GRID, .85)
        g.segment(left - 9, y(f), left, y(f), BLACK, 1.4)
        label(left - 16, y(f), format(f, tick_format), 25, 'rm')
    outline((left, top, right, bottom), 1.5)
    label((left + right) / 2, bottom + 69, 'Input Fidelity', 31)
    vertical_label(left - (102 if fidelity else 100), (top + bottom) / 2,
                   'Output Fidelity' if fidelity else 'Success Probability')

    if pumping is not None:
        pumping_lines(pumping, x, y, quantity)
    if show_nested:
        baseline_inputs = sorted(k for graph, k in baseline if graph == 'path') if pumping else INPUTS
        traces = {
            graph: [(x(k / 1000), y(float(baseline[graph, k][quantity]))) for k in baseline_inputs]
            for graph in COLORS
        }
        nested_line(traces['path'], traces['cycle'])
    if pumping is not None:
        pumping_markers(pumping, x, y, quantity)
    assert all(lo < float(r[quantity]) < hi for r in rows)
    if fidelity:
        fidelity_inset(rows, x, y, fit_inset)
        draw_matched_fidelities(rows, x, y, 3.75, connect_pairs=False, mark_partial_coupling=False)
    else:
        for r in rows:
            n, graph = int(r['N']), r['graph']
            if pumping is not None:
                # From left to right: MER, non-MER, and pumping at the nominal input.
                offset = -.0076 if graph == 'path' else -.0038
            else:
                offset = (n - 9) * .00175 - (.00315 if graph == 'cycle' else 0.)
            g.marker(x(int(r['Fin1000']) / 1000 + offset), y(float(r[quantity])),
                     n - 1, COLORS[graph], 4.2)
    legend(right + 10, show_nested, show_pumping=pumping is not None)
