"""Redraw manuscript Fig. 9 with the exact, nondecreasing 5T circuit family."""
import argparse
import csv
import math

from PIL import Image, ImageDraw

import graphics


ROOT = graphics.ROOT
BLACK = '#000000'
COLORS = {5: '#4682b4', 3: '#ffa500'}
PUMP_COLOR = '#79588e'
INPUTS = [k / 1000 for k in range(700, 951, 25)]


def label(x, y, string, size, anchor='mm', bold=False):
    graphics.text(x, y, string, size, bold=bold, anchor=anchor, color=BLACK)


def vertical_label(x, y, string):
    font = graphics.font(31)
    l, t, r, b = font.getbbox(string)
    mask = Image.new('L', (r-l, b-t))
    ImageDraw.Draw(mask).text((-l, -t), string, fill=255, font=font)
    rotated = mask.transpose(Image.Transpose.ROTATE_90)
    cx, cy = graphics.xy((x, y))
    graphics.im.paste(BLACK, (cx-rotated.width//2, cy-rotated.height//2), rotated)


def outline(box, width=1):
    left, top, right, bottom = box
    graphics.draw.rectangle((graphics.xy((left, top)), graphics.xy((right, bottom))),
                            outline=BLACK, width=round(width*graphics.S))


def legend(x, with_pumping=False):
    top = 80 if with_pumping else 179
    outline((x, top, x+164, top+(602 if with_pumping else 405)))
    label(x+82, top+28, 'Shape' if with_pumping else 'Shape (N)', 26, bold=True)
    for i, n in enumerate(range(4, 10)):
        y = top + 65 + i * 37
        graphics.marker(x+49, y, n, BLACK, 4.9)
        label(x+69, y, f'N={n}', 25, 'lm')
    label(x+82, top+299, 'Color' if with_pumping else 'Color (R)', 26, bold=True)
    for r, y in ((5, top+339), (3, top+377)):
        graphics.marker(x+49, y, 4, COLORS[r], 5.1)
        label(x+69, y, f'R={r}', 25, 'lm')
    if with_pumping:
        graphics.segment(x+10, top+404, x+154, top+404, '#bcbcbc', 1)
        label(x+82, top+429, '2 Level Nested', 22, bold=True)
        nested_text = 'N=9'
        dash_width, gap = 30, 10
        text_width = graphics.font(22).getlength(nested_text) / graphics.S
        row_left = x + 82 - (dash_width + gap + text_width) / 2
        graphics.dashed([(row_left, top+468), (row_left+dash_width, top+468)], 9, 6, BLACK, 2.7)
        label(row_left+dash_width+gap, top+468, nested_text, 22, 'lm')
        graphics.segment(x+10, top+497, x+154, top+497, '#bcbcbc', 1)
        label(x+82, top+525, 'Pumping', 24, bold=True)
        graphics.segment(x+23, top+565, x+65, top+565, PUMP_COLOR, 1.8)
        graphics.marker(x+44, top+565, 4, PUMP_COLOR, 4.8, filled=False)
        label(x+75, top+565, 'R=2', 23, 'lm')


def nested_legend(right, bottom):
    left, top = right-224, bottom-77
    graphics.draw.rectangle((graphics.xy((left, top)), graphics.xy((right-5, bottom-5))), fill='white')
    outline((left, top, right-5, bottom-5))
    graphics.dashed([(left+9, top+36), (left+39, top+36)], 10, 6, BLACK, 3)
    label(left+44, top+22, '2 Level Nested', 24, 'lm')
    label(left+44, top+51, '(N=9, R=5)', 24, 'lm')


def fidelity_offset(n, r):
    slot = 2*(n-4) + (r == 5)
    return (slot-5.5)*.00165


def panel(letter, box, quantity, limits, ticks, rows, baseline, register_columns=False,
          shared_legend=False, inset=False, pumping=None):
    left, top, right, bottom = box
    lo, hi = limits
    def x(value):
        return left + (value-.68) * (right-left) / .29
    def y(value):
        return bottom - (value-lo) * (bottom-top) / (hi-lo)

    fidelity = quantity == 'F_out'
    label(left-10, 22, f'({letter})', 32, 'lm', bold=True)
    for fin in INPUTS:
        xx = x(fin)
        graphics.segment(xx, top, xx, bottom, '#e3e3e3', .7)
        graphics.segment(xx, bottom, xx, bottom+10, BLACK, 1.4)
        label(xx, bottom+16, f'{fin:g}', 23, 'mt')
    for v in ticks:
        yy = y(v)
        graphics.segment(left, yy, right, yy, '#e3e3e3', .7)
        graphics.segment(left-10, yy, left, yy, BLACK, 1.4)
        label(left-15, yy, f'{v:.3f}' if fidelity else f'{v:g}', 23, 'rm')
    outline(box, 1.5)
    label((left+right)/2, bottom+68, 'Input Fidelity', 31)
    vertical_label(left-(105 if fidelity else 102), (top+bottom)/2,
                   'Output Fidelity' if fidelity else 'Success Probability')

    if pumping is not None:
        for curve in pumping.values():
            assert all(lo <= value <= hi for value in curve[quantity])
            line = [graphics.xy((x(fin), y(value))) for fin,value in zip(curve['F_in'], curve[quantity])]
            graphics.draw.line(line, fill=PUMP_COLOR, width=round((1.7 if fidelity else 1.15)*graphics.S))
    points = [(x(float(b['F_in'])), y(float(b[quantity]))) for b in baseline]
    graphics.dashed(points, 11, 8, BLACK, 3.1)
    if pumping is not None:
        for n, curve in pumping.items():
            # Alternate the symbol locations on the nearly coincident same-parity curves.
            marks = range(3+9*(n-4), len(curve['F_in']), 78) if fidelity else range(0,len(curve['F_in']),25)
            for i in marks:
                graphics.marker(x(curve['F_in'][i]), y(curve[quantity][i]), n, PUMP_COLOR,
                                4.8 if fidelity else 4.2, filled=False)
    # Paint the smaller blue star last when two N=9 probabilities nearly coincide.
    plot_rows = rows if fidelity else sorted(rows, key=lambda row: int(row['R_cap']))
    for row in plot_rows:
        n, r = int(row['N']), int(row['R_cap'])
        fin, value = float(row['F_in']), float(row[quantity])
        assert lo <= value <= hi
        if fidelity:
            offset, radius = fidelity_offset(n, r), 3.7
        elif pumping is not None:
            offset, radius = (-.0076 if r == 5 else -.0038), 3.1
        elif register_columns:
            # Both columns share the nominal input. Anchor R=5 to its tick.
            offset, radius = (-.0026 if r == 3 else 0.), 2.85
        elif n == 9:
            offset, radius = 0., (3.6 if r == 3 else 2.25)
        else:
            offset = (9-n)*.00155 + (.00073 if r == 5 else -.00073)
            radius = 2.25
        graphics.marker(x(fin+offset), y(value), n, COLORS[r], radius)
    if not shared_legend:
        if pumping is None:
            nested_legend(right, bottom)
        legend(right+8, with_pumping=pumping is not None)
    if inset:
        high_fidelity_inset(rows, x, y, below_baselines=pumping is not None)


def high_fidelity_inset(rows, parent_x, parent_y, below_baselines=False):
    """Magnify the last three input-fidelity groups with the main panel's horizontal offsets."""
    inputs = (.9, .925, .95)
    points = [row for row in rows if float(row['F_in']) in inputs]
    assert len(points) == 36
    left, top, right, bottom = (505, 492, 982, 683) if below_baselines else (185, 229, 704, 412)
    x_min, x_max = .8875, .9625
    y_min, y_max = .9828, .9875
    ticks = (.983, .984, .985, .986, .987)
    values = [float(row['F_out']) for row in points]
    if min(values) <= y_min or max(values) >= y_max:
        span = max(values)-min(values)
        step = next(s for s in (.001,.002,.0025,.005,.01,.02,.05,.1) if 5*s >= span)
        a, b = math.floor(min(values)/step), math.ceil(max(values)/step)
        ticks = [i*step for i in range(a,b+1)]
        y_min, y_max = (a-.2)*step, (b+.2)*step
    selection = (graphics.xy((parent_x(x_min), parent_y(y_max))),
                 graphics.xy((parent_x(x_max), parent_y(y_min))))
    graphics.draw.rectangle(selection, outline='#72787c', width=graphics.S)
    graphics.segment(right, top, parent_x(x_max if below_baselines else x_min), parent_y(y_min),
                     '#909599', 1)
    graphics.draw.rectangle((graphics.xy((left, top)), graphics.xy((right, bottom))),
                            fill='white', outline='#626262', width=graphics.S)
    x0, x1 = left+61, right-13
    y0, y1 = top+8, bottom-26

    def x(value):
        return x0+(value-x_min)*(x1-x0)/(x_max-x_min)

    def y(value):
        return y1-(value-y_min)*(y1-y0)/(y_max-y_min)

    for tick in ticks:
        graphics.segment(x0, y(tick), x1, y(tick), '#e0e0e0')
        digits = 4 if abs(tick-round(tick,3)) > 1e-10 else 3
        label(x0-6, y(tick), f'{tick:.{digits}f}', 16, 'rm')
    for fin in inputs:
        xx = x(fin)
        graphics.segment(xx, y0, xx, y1, '#e7e7e7')
        graphics.segment(xx, y1, xx, y1+4)
        label(xx, y1+6, f'{fin:.3f}', 17, 'mt')
    graphics.segment(x0, y0, x0, y1)
    graphics.segment(x0, y1, x1, y1)
    for row in points:
        n, r = int(row['N']), int(row['R_cap'])
        xx = x(float(row['F_in']) + fidelity_offset(n, r))
        yy = y(float(row['F_out']))
        assert x0 < xx < x1 and y0 < yy < y1
        graphics.marker(xx, yy, n, COLORS[r], 4.4)
