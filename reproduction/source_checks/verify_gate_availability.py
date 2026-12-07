"""Count H/B availability for the connected four- to seven-vertex LC orbits in Table V (Table S1)."""

import argparse
import csv
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import permutations, product
import re
from pathlib import Path


@lru_cache(maxsize=None)
def canonical(rows):
    """Order vertices by degree, minimizing the adjacency rows among ties."""
    degree_classes = defaultdict(list)
    for vertex, row in enumerate(rows):
        degree_classes[row.bit_count()].append(vertex)
    orders = [permutations(vertices) for _, vertices in sorted(degree_classes.items())]

    def relabel(parts):
        order = sum(parts, ())
        return tuple(
            sum(1 << j for j, v in enumerate(order) if rows[u] & (1 << v))
            for u in order
        )

    return min(relabel(parts) for parts in product(*orders))


def add_vertex(graphs, n):
    # Every connected graph has a vertex whose deletion leaves a connected graph.
    result = set()
    new_bit = 1 << (n - 1)
    for graph in graphs:
        for neighbors in range(1, new_bit):
            rows = tuple(row | new_bit if neighbors & (1 << i) else row
                         for i, row in enumerate(graph))
            result.add(canonical((*rows, neighbors)))
    return result


def lc_orbits(graphs):
    remaining = graphs.copy()
    while remaining:
        orbit = [remaining.pop()]
        for rows in orbit:
            for neighbors in rows:
                # Complement exactly the edges between two distinct neighbors.
                transformed = tuple(
                    row ^ (neighbors & ~(1 << i)) if neighbors & (1 << i) else row
                    for i, row in enumerate(rows)
                )
                graph = canonical(transformed)
                if graph in remaining:
                    remaining.remove(graph)
                    orbit.append(graph)
        yield orbit


def bipartite(rows):
    colors = {0: 0}
    queue = [0]
    for u in queue:
        for v in range(len(rows)):
            if rows[u] & (1 << v):
                if v in colors:
                    if colors[u] == colors[v]:
                        return False
                else:
                    colors[v] = 1 - colors[u]
                    queue.append(v)
    return True


def leaf_count(rows):
    return sum(row.bit_count() == 1 for row in rows)


def edge_count(rows):
    return sum(row.bit_count() for row in rows) // 2


def listed_orbits(tex):
    table = tex.split(r'\textbf{EC}', 1)[1].split(r'\label{tab:lc_orbit_leaves}', 1)[0]
    counts = defaultdict(Counter)
    for line in table.splitlines():
        if not re.match(r'\s*\d+\s*&', line):
            continue
        cells = line.strip().rstrip('\\').split('&')
        for first in (0, 5):
            group = cells[first:first + 5]
            if group[0].strip():
                _, n, size, mer_leaves, max_leaves = (
                    int(re.search(r'\d+', cell).group()) for cell in group
                )
                counts[n][size, mer_leaves, max_leaves] += 1
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('manuscript', nargs='?', type=Path, help='also compare with Table V in main.tex')
    manuscript = parser.parse_args().manuscript
    table = listed_orbits(manuscript.read_text(encoding='utf-8')) if manuscript else None
    archived = defaultdict(Counter)
    data = Path(__file__).resolve().parents[1] / "data"
    with (data / "lc_orbit_leaves.csv").open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            key = tuple(int(row[k]) for k in (
                "orbit_size", "min_mer_leaves", "max_mer_leaves", "max_orbit_leaves"
            ))
            archived[int(row["n"])][key] += 1
    graphs = {(0,)}
    print('n  orbits  bipartite_MER  MER_with_leaf  either')
    totals = [0] * 4
    for n in range(2, 8):
        graphs = add_vertex(graphs, n)
        if n < 4:
            continue
        classes = Counter()
        leaf_ranges = Counter()
        counts = [0] * 4
        for orbit in lc_orbits(graphs):
            min_edges = min(map(edge_count, orbit))
            mers = [g for g in orbit if edge_count(g) == min_edges]
            h = any(map(bipartite, mers))
            max_mer_leaves = max(map(leaf_count, mers))
            min_mer_leaves = min(map(leaf_count, mers))
            max_orbit_leaves = max(map(leaf_count, orbit))
            if max_mer_leaves != max_orbit_leaves:
                raise ValueError(f'No MER attains the maximum leaf count in an orbit at n={n}')
            if any(map(bipartite, orbit)) and not all(map(bipartite, mers)):
                raise ValueError(f'Found a non-bipartite MER in an orbit with a bipartite member at n={n}')
            b = max_mer_leaves > 0
            for i, present in enumerate((True, h, b, h or b)):
                counts[i] += int(present)
            classes[len(orbit), max_mer_leaves, max_orbit_leaves] += 1
            leaf_ranges[len(orbit), min_mer_leaves, max_mer_leaves, max_orbit_leaves] += 1
        if leaf_ranges != archived[n]:
            raise ValueError(f"Orbit sizes or leaf counts differ from lc_orbit_leaves.csv at n={n}")
        if table is not None and classes != table[n]:
            raise ValueError(f'Orbit sizes and leaf counts differ from Table V at n={n}')
        print(n, *counts, sep='  ')
        totals = [a + b for a, b in zip(totals, counts)]
    print('total', *totals, sep='  ')


if __name__ == '__main__':
    main()
