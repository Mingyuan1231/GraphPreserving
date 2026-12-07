"""Re-evaluate the published circuits and protocols, then redraw the figures."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'data'
sys.path.insert(0, str(ROOT / 'src'))
import draw9
import draw11
import five_model as five
import four_model as four
from five_score import exact_winner
from four_score import exact as four_exact
from schematic_nested import render as draw_nested
from schematic_pumping import render as draw_pumping

GRID = np.arange(700, 951)
FS = GRID / 1000
METRICS = ('F_out', 'P_succ')


def read(name):
    with (DATA / name).open(newline='', encoding='utf-8-sig') as stream:
        return list(csv.DictReader(stream))


def save(path, rows):
    with path.open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def compare(row, computed, fields=METRICS):
    expected = [float(row[field]) for field in fields]
    np.testing.assert_allclose(computed, expected, atol=2e-12, rtol=0)
    row.update(zip(fields, map(float, computed)))


def nested_four(graph):
    check_b, check_a = four.color_check_kernels(graph)
    def cell(raw, first, second):
        stage = np.einsum('kij,fi,fj->fk', first, raw, raw)
        stage = np.einsum('kij,fi,fj->fk', second, stage, raw)
        success = stage.sum(axis=1)
        return stage / success[:, None], success
    level, s1 = cell(four.raw_distribution(FS), check_a, check_b)
    final, s2 = cell(level, check_b, check_a)
    return s1, s2, final[:, 0], s1**3 * s2


def scatter(points, number):
    for row in points:
        n = int(row['N'])
        if number == 9:
            registers = int(row['R_used'])
            ops = [five.parse(token) for token in row['circuit'].split()]
            five.check_shape(ops, n, registers)
            values = exact_winner(ops, n, registers, float(row['F_in']))
        else:
            fidelity = np.array([int(row['Fin1000']) / 1000])
            score = four_exact(row['graph'], n, row['circuit'], fidelity)
            values = [metric.item() for metric in score]
        compare(row, values)


def figure9(destination, rescore):
    rows = read('fig9_points.csv')
    baseline = read('fig9_nested.csv')
    pumps = read('fig9_pumping.csv')
    assert len(rows) == 132 and len(baseline) == 251 and len(pumps) == 1506
    if rescore:
        scatter(rows, 9)
        nested = five.nested(FS, first_order=(five.A, five.B), second_order=(five.B, five.A))
        for i, row in enumerate(baseline):
            compare(row, [metric[i] for metric in nested], ('s1', 's2', *METRICS))
        calculated = draw9.pumping(FS)
        for row in pumps:
            n, i = int(row['N']), int(row['Fin1000']) - 700
            compare(row, [calculated[n][field][i] for field in METRICS])
    curves = {}
    for n in draw9.COUNTS:
        block = [row for row in pumps if int(row['N']) == n]
        assert [int(row['Fin1000']) for row in block] == list(GRID)
        curves[n] = {key: [float(row[key]) for row in block] for key in ('F_in', *METRICS)}
    save(destination / 'fig9_points.csv', rows)
    save(destination / 'fig9_nested.csv', baseline)
    save(destination / 'fig9_pumping.csv', pumps)
    draw9.draw_figure(rows, baseline, curves, destination / 'fig9.png')


def figure11(destination, rescore):
    rows = read('fig11_points.csv')
    baseline = read('fig11_nested.csv')
    pumps = read('fig11_pumping.csv')
    assert len(rows) == 110 and len(baseline) == 502 and len(pumps) == 2510
    if rescore:
        scatter(rows, 11)
    curves = {}
    for graph in four.GRAPHS:
        curves[graph] = {}
        if rescore:
            nest = nested_four(graph)
            for row in baseline:
                if row['graph'] == graph:
                    i = int(row['Fin1000']) - 700
                    compare(row, [metric[i] for metric in nest], ('s1', 's2', *METRICS))
            recalculated = draw11.pumping(graph, FS)
        for n in draw11.COUNTS:
            block = [row for row in pumps if row['graph'] == graph and int(row['N']) == n]
            assert [int(row['Fin1000']) for row in block] == list(GRID)
            if rescore:
                for i, row in enumerate(block):
                    compare(row, recalculated[n][:, i])
            curves[graph][n] = np.array([[float(row[key]) for row in block] for key in METRICS])
    index = {(row['graph'], int(row['Fin1000'])): row for row in baseline}
    save(destination / 'fig11_points.csv', rows)
    save(destination / 'fig11_nested.csv', baseline)
    save(destination / 'fig11_pumping.csv', pumps)
    draw11.render(rows, index, curves, destination / 'fig11.png')


def figure10(destination, redraw_vector, retest_readout):
    record = json.loads((DATA / 'fig10_circuit.json').read_text(encoding='utf-8'))
    numbering = json.loads((DATA / 'fig10_gate_numbering.json').read_text(encoding='utf-8'))
    tokens = []
    for kind, gate, a, b, leaf in record['candidate']['ops']:
        if kind == 3:
            basis = {1: 'X', 3: 'Z'}[gate]
            tokens.append(f'M{basis}({a})')
        elif kind == 1:
            tokens.append(f"H{numbering['H_code_to_paper'][str(gate)]}({a},{b})")
        else:
            tokens.append(f"B{numbering['B_code_to_paper'][str(gate)]}({a},{b};{leaf})")
    ops = [five.parse(token) for token in tokens]
    five.check_shape(ops, 6, 5)
    fidelity, success = exact_winner(ops, 6, 5, .8)
    validation = json.loads((DATA / 'fig10_readout_validation.json').read_text())
    mc = validation['independent_node_readouts']
    if retest_readout:
        from retest_figure10 import retest
        rerun = retest(mc['seed'], False)
        for key in ('trials', 'accepted', 'accepted_target'):
            assert rerun[key] == mc[key], (key, rerun[key], mc[key])
    np.testing.assert_allclose((fidelity, success), (mc['exact_F_out'], mc['exact_P_success']), rtol=0, atol=2e-12)
    assert (round(fidelity, 3), round(success, 3)) == (.984, .152)
    save(destination / 'fig10_results.csv', [dict(F_in=.8, N=6, R=5, F_out=fidelity, P_succ=success,
         trials=mc['trials'], accepted=mc['accepted'], target=mc['accepted_target'],
         mc_F_out=mc['F_out'], mc_P_succ=mc['P_success'], circuit=' '.join(tokens))])
    vector = DATA / 'fig10_vector.pdf'
    if redraw_vector:
        vector = destination / 'fig10_vector.pdf'
        subprocess.run([sys.executable, str(ROOT / 'src' / 'schematic_fig10.py'), str(vector)], check=True)
    converter = shutil.which('pdftoppm')
    if not converter:
        raise RuntimeError('Fig. 10 requires Poppler pdftoppm on PATH.')
    subprocess.run([converter, '-png', '-scale-to', '4800', '-singlefile', str(vector),
                    str(destination / 'fig10')], check=True)


def figure15(destination):
    from gain_plot import draw
    rows = []
    for f in np.linspace(0., 1., 1001):
        q4, q5 = (1-f)/15, (1-f)/31
        f4 = (f*f+f*q4+2*q4*q4)/(f*f+10*f*q4+53*q4*q4)
        f5 = (f*f+3*f*q5+4*q5*q5)/(f*f+22*f*q5+233*q5*q5)
        rows.append(dict(F_in=f, gain_4q=f4-f, gain_5t=f5-f))
    save(destination / 'fig15.csv', rows)
    draw(rows, destination / 'fig15.svg')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=ROOT/'generated')
    parser.add_argument('--plot-only', action='store_true', help='Read the saved scatter and baseline values.')
    parser.add_argument('--redraw-vector', action='store_true', help='Rebuild the Fig. 10 PDF from gate records before rasterizing.')
    parser.add_argument('--retest-fig10', action='store_true', help='Repeat the seeded 10-million-trial node-readout simulation.')
    parser.add_argument('--check-pixels', action='store_true', help='Check the RGB pixels of Figs. 9–13 against the manuscript.')
    args = parser.parse_args()
    out = args.output.resolve()
    if out == DATA or DATA in out.parents:
        parser.error('Choose an output directory outside the reference data directory.')
    out.mkdir(parents=True, exist_ok=True)
    figure9(out, not args.plot_only)
    figure10(out, args.redraw_vector, args.retest_fig10)
    figure11(out, not args.plot_only)
    draw_nested(out / 'fig9_nested.csv', out / 'fig12.png')
    draw_pumping(out / 'fig13.png')
    figure15(out)
    if args.check_pixels:
        reference = json.loads((ROOT / 'pixel_hashes.json').read_text())
        for name, digest in reference.items():
            with Image.open(out / f'{name}.png') as picture:
                actual = hashlib.sha256(picture.convert('RGB').tobytes()).hexdigest()
            if actual != digest:
                raise ValueError(f'{name} differs from the reference rendering; verify fonts and library versions.')
    print(f'Wrote results to {out}')


if __name__ == '__main__':
    main()
