"""Draw the simplified 5T circuit from its independent retest record.

One horizontal wire is one five-qubit graph-state copy position. Gate blocks
and individual measurements are unchanged. The four terminal measurements
share displayed step 10. A measured position is left empty until its next use,
when the next numbered input is loaded. The saved computational order is kept.
"""
from pathlib import Path
import hashlib
import json
import os
import sys

from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor, black, white

HERE = Path(__file__).resolve().parents[1] / 'data'
SOURCE = HERE / 'fig10_circuit.json'
BEFORE = hashlib.sha256(SOURCE.read_bytes()).hexdigest()
record = json.loads(SOURCE.read_text(encoding='utf-8'))
candidate = record['candidate']
ops = candidate['ops']
assert len(ops) == candidate['length'] == 13
numbering_file = HERE / 'fig10_gate_numbering.json'
numbering = json.loads(numbering_file.read_text(encoding='utf-8'))
assert numbering['signed_Pauli_images_checked'] == 88

display_indices = {
    1: {int(k): v for k, v in numbering['H_code_to_paper'].items()},
    2: {int(k): v for k, v in numbering['B_code_to_paper'].items()},
}

# Reconstruct input acquisitions independently from the saved reload ledger.
live = [True] * 5
reloads, acquisitions = [], []
used = 5
for step, (kind, gate, a, b, leaf) in enumerate(ops, 1):
    slots = [a] if kind == 3 else [a, b]
    before = []
    for slot in slots:
        if not live[slot - 1]:
            before.append(slot)
            used += 1
            live[slot - 1] = True
            acquisitions.append(dict(before_step=step, position=slot, input=used))
    reloads.append(before)
    if kind == 3:
        assert a != 1
        live[a - 1] = False
assert reloads == candidate['reload_before']
assert used == candidate['actual_inputs'] == 6
assert sum(o[0] == 1 for o in ops) == 6
assert sum(o[0] == 2 for o in ops) == 2
assert sum(o[0] == 3 for o in ops) == 5
assert all(o[0] == 3 for o in ops[9:])
assert {o[2] for o in ops[9:]} == {2, 3, 4, 5}
assert not any(reloads[9:])
display_steps = list(range(1, 10)) + [10] * 4
measurement_rounds = [
    dict(step=7, operation_indices=[7], copies=[4]),
    dict(step=10, operation_indices=[10, 11, 12, 13], copies=[3, 2, 4, 5]),
]

pdfmetrics.registerFont(TTFont('CircuitRoman', str(Path(os.environ.get('GRAPH_FONTS', 'C:/Windows/Fonts')) / 'times.ttf')))
pdfmetrics.registerFont(TTFont('CircuitItalic', str(Path(os.environ.get('GRAPH_FONTS', 'C:/Windows/Fonts')) / 'timesi.ttf')))
pdf_dir = Path(sys.argv[1]).resolve().parent
pdf_dir.mkdir(parents=True, exist_ok=True)
pdf_path = Path(sys.argv[1]).resolve()
page_w, page_h = 1310, 555
c = canvas.Canvas(str(pdf_path), pagesize=(page_w, page_h))
c.setTitle('Shorter 5T circuit: six inputs, five copy positions')
c.setAuthor('GraphPreservingReview')

H_FILL = HexColor('#f6dddd')
B_FILL = HexColor('#dcecf6')
M_FILL = HexColor('#edf0f3')
INPUT_FILL = HexColor('#e3f1e6')
MUTED = HexColor('#555b65')
ys = {r: 416 - (r - 1) * 83 for r in range(1, 6)}
step_xs = {}
x = 148
for i, display_step in enumerate(display_steps):
    if display_step not in step_xs:
        if i:
            x += 108 + (42 if reloads[i] else 0)
        step_xs[display_step] = x
xs = [step_xs[display_step] for display_step in display_steps]
assert len(step_xs) == 10 and len(set(xs[9:])) == 1
input_xs = {a['before_step']: xs[a['before_step'] - 1] - 63 for a in acquisitions}
neighbors = {1: 2, 3: 2, 5: 4}

def text(x, y, value, size=18, font='CircuitRoman', color=black, center=True):
    c.setFillColor(color)
    c.setFont(font, size)
    (c.drawCentredString if center else c.drawString)(x, y, str(value))

def subscript(x, y, base, index, size=25):
    small = size * .63
    bw = pdfmetrics.stringWidth(base, 'CircuitItalic', size)
    sw = pdfmetrics.stringWidth(str(index), 'CircuitRoman', small)
    start = x - (bw + sw) / 2
    text(start, y, base, size, 'CircuitItalic', center=False)
    text(start + bw, y - 5, index, small, center=False)

def box(x, y, fill, w=49, h=37):
    c.setFillColor(fill)
    c.setStrokeColor(black)
    c.setLineWidth(1.3)
    c.rect(x - w / 2, y - h / 2, w, h, stroke=1, fill=1)

def wire(x1, y, x2):
    assert x2 >= x1
    c.setStrokeColor(black)
    c.setLineWidth(1.4)
    c.line(x1, y, x2, y)

def arrow(x, y):
    c.setFillColor(black)
    p = c.beginPath()
    p.moveTo(x, y)
    p.lineTo(x - 9, y + 4)
    p.lineTo(x - 9, y - 4)
    p.close()
    c.drawPath(p, stroke=0, fill=1)

# Each position has disjoint wire segments, separated by destructive readout
# and acquisition of a new copy. No wire continues through an empty position.
for position, y in ys.items():
    subscript(25, y - 6, 'C', position, 26)
    start = 83 + 23
    active = True
    for step, op in enumerate(ops, 1):
        if position in reloads[step - 1]:
            assert not active
            start = input_xs[step] + 23
            active = True
        if op[0] == 3 and op[2] == position:
            assert active
            wire(start, y, xs[step - 1] - 24.5)
            active = False
    if active:
        assert position == 1
        wire(start, y, 1250)
        arrow(1250, y)
        text(1280, y - 7, 'out', 23)

# Ordered copy arguments are explicit: exchanging the two indices may change
# the operation. The B leaf-neighbor pair refers to vertices of the 5T graph.
text(52, 529, 'step', 16, color=MUTED)
text(52, 504, 'copies', 16, color=MUTED)
text(52, 480, 'leaf-nbr.', 15, color=MUTED)
for display_step, x in step_xs.items():
    text(x, 529, display_step, 17, color=MUTED)
for step, (kind, gate, a, b, leaf) in enumerate(ops, 1):
    x = xs[step - 1]
    if kind == 3:
        y = ys[a]
        box(x, y, M_FILL)
        # Use the original GraphMeasure basis_idx convention: 1=X, 3=Z.
        subscript(x, y - 7, 'M', {1: 'X', 3: 'Z'}[gate], 25)
    else:
        text(x, 504, f'({a},{b})', 17)
        if kind == 2:
            text(x, 480, f'({leaf},{neighbors[leaf]})', 16)
        c.setStrokeColor(black)
        c.setLineWidth(1.5)
        c.line(x, ys[a], x, ys[b])
        for position in (a, b):
            box(x, ys[position], H_FILL if kind == 1 else B_FILL)
            subscript(x, ys[position] - 7, 'H' if kind == 1 else 'B', display_indices[kind][gate], 25)

# Initial copies and the later acquisition are numbered once, 1 through 6.
for position, y in ys.items():
    box(83, y, INPUT_FILL, 46, 35)
    subscript(83, y - 7, '\u03c1', position, 25)
for acquisition in acquisitions:
    step, position, number = (acquisition[k] for k in ('before_step', 'position', 'input'))
    x, y = input_xs[step], ys[position]
    box(x, y, INPUT_FILL, 46, 35)
    subscript(x, y - 7, '\u03c1', number, 25)

# Symbol legend only; performance and simulation details belong in the caption.
legend_y = 24
for lx, fill, symbol, index, label in [
    (150, H_FILL, 'H', 'k', 'H-group operation'),
    (440, B_FILL, 'B', 'k', 'B-group operation'),
    (730, M_FILL, 'M', 'Z/X', 'measurement'),
    (1020, INPUT_FILL, '\u03c1', 'i', 'fresh input'),
]:
    box(lx, legend_y + 3, fill, 49, 31)
    subscript(lx, legend_y - 4, symbol, index, 22)
    text(lx + 37, legend_y - 4, label, 19, center=False)
c.save()
