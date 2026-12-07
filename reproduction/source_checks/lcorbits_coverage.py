"""Count structural H/B availability in the official LCOrbits.jl database (Python 3.11+).

Run: python source_checks/lcorbits_coverage.py --output data/lcorbits_hb_coverage.csv
Add --css-matches data/lcorbits_css_matches.csv to list the matching equivalence classes.
Use --cache DIR to reuse the official archives. Each connected orbit has weight one.
The mer_* columns refer to the single representative stored in the summary.
The any_mer_* columns allow any minimum-edge representative in the orbit.
all_mer_h counts orbits in which every minimum-edge representative is bipartite.
The full_* columns use every unlabelled graph in the orbit and are available at n=4..9.
"""

import argparse
import csv
import hashlib
import io
import lzma
import os
import re
import shutil
import sys
import tarfile
import tempfile
import tomllib
import urllib.request
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager, nullcontext
from functools import lru_cache
from itertools import combinations
from pathlib import Path

REPO = "https://raw.githubusercontent.com/QuantumSavory/LCOrbits.jl/"
MANIFEST = REPO + "c091f2e657b633fd04e72ffa35cb685ed1433d1d/Artifacts.toml"
EDGES = re.compile(rb"\d+-\d+")
INDEX = {f"{i}-{j}".encode(): (i, j) for i in range(13) for j in range(13)}
FIELDS = (
    "n orbits mer_h mer_b mer_h_only mer_b_only mer_both mer_either mer_neither "
    "any_mer_h any_mer_b any_mer_both any_mer_either all_mer_h "
    "orbit_h orbit_b orbit_either orbit_h_missed_by_mer orbit_b_missed_by_mer "
    "full_mer_h_varies full_mer_b_varies full_any_mer_b full_any_mer_both "
    "full_mer_leaf_count_varies full_any_mer_attains_orbit_max_leaves full_different_ec_ids "
    "css_self_dual css_doubly_even css_both"
).split()
SELF_DUAL, DOUBLY_EVEN, BOTH, NONBIPARTITE = 1, 2, 4, 8
CSS_COLUMNS = {"css_self_dual": SELF_DUAL, "css_doubly_even": DOUBLY_EVEN, "css_both": BOTH}


def archive_for(cache, entry):
    info = entry["download"][0]
    url = info["url"].replace("https://github.com/QuantumSavory/LCOrbits.jl/raw/", REPO)
    path = cache / url.rsplit("/", 1)[1]
    if not path.exists():
        with urllib.request.urlopen(url, timeout=90) as src, tempfile.NamedTemporaryFile(
            dir=cache, delete=False
        ) as dst:
            try:
                shutil.copyfileobj(src, dst)
            except BaseException:
                dst.close()
                Path(dst.name).unlink(missing_ok=True)
                raise
        Path(dst.name).replace(path)
    with path.open("rb") as src:
        if hashlib.file_digest(src, "sha256").hexdigest() != info["sha256"]:
            raise ValueError(f"Archive hash mismatch: {path}")
    return path


@contextmanager
def records(path):
    with lzma.open(path) as decompressed, tarfile.open(fileobj=decompressed, mode="r|") as tar:
        member = tar.next()
        if member is None or member.name != path.name.removesuffix(".tar.xz"):
            raise ValueError(f"Unexpected archive: {path}")
        with io.BufferedReader(tar.extractfile(member)) as stream:
            yield stream


def graph_rows(n, edge_string, base=0):
    rows = [0] * n
    for token in EDGES.findall(edge_string):
        u, v = INDEX[token]
        u -= base
        v -= base
        rows[u] |= 1 << v
        rows[v] |= 1 << u
    return rows


def color_class(rows):
    # Vertices at the same BFS level must have no edges between them.
    seen = frontier = 1
    color = 0
    even_level = True
    while frontier:
        if even_level:
            color |= frontier
        even_level = not even_level
        adjacent = 0
        level = frontier
        while level:
            bit = level & -level
            adjacent |= rows[bit.bit_length() - 1]
            level ^= bit
        if adjacent & frontier:
            return None
        frontier = adjacent & ~seen
        seen |= frontier
    if seen.bit_count() != len(rows):
        raise ValueError("Expected a connected graph")
    return color


def is_bipartite(rows):
    return color_class(rows) is not None


def css_flags(rows):
    """Test the X code of both bipartite CSS presentations, including rectangular ones."""
    color = color_class(rows)
    if color is None:
        return NONBIPARTITE
    n = len(rows)
    flags = 0
    for side in (color, ((1 << n) - 1) ^ color):
        generators = [row | (1 << i) for i, row in enumerate(rows) if side & (1 << i)]
        orthogonal = (all(row.bit_count() % 2 == 0 for row in generators)
                      and all((a & b).bit_count() % 2 == 0 for a, b in combinations(generators, 2)))
        self_dual = orthogonal and 2 * len(generators) == n
        doubly_even = orthogonal and all(row.bit_count() % 4 == 0 for row in generators)
        if self_dual:
            flags |= SELF_DUAL
        if doubly_even:
            flags |= DOUBLY_EVEN
        if self_dual and doubly_even:
            flags |= BOTH
    return flags


def orbit_can_have_leaf(rows, has_leaf):
    # A connected graph state's weight-two stabilizer is either a leaf generator
    # or the product of the two generators on true or false twins. LC preserves
    # support. An LC at a true twin exposes a leaf; for false twins, first
    # complement at any shared neighbor to make them true twins.
    return (has_leaf or len(set(rows)) < len(rows)
            or len({row | (1 << u) for u, row in enumerate(rows)}) < len(rows))


def frame_changes(g, v, bits):
    def lc(graph, u):
        neighbors = graph[u]
        return tuple(row ^ (neighbors ^ bit) if neighbors & bit else row for row, bit in zip(graph, bits))

    if g[v].bit_count() > 1:
        yield lc(g, v)
    later_neighbors = g[v] & ~((2 << v) - 1)
    if later_neighbors:
        w = (later_neighbors & -later_neighbors).bit_length() - 1
        # A pivot on true twins leaves the labelled graph unchanged.
        if (g[v] ^ bits[w]) != (g[w] ^ bits[v]):
            yield lc(lc(lc(g, v), w), v)


def find_mer(rows, min_edges, *, require_leaf, bipartite=None):
    """Find a MER with the requested properties by exhaustive local-frame search.

    A graph-state stabilizer is a graph in a new local Pauli frame precisely when
    the local X-coordinate rows are independent. At vertex v its new X row can be
    X, X+Z, or Z. Freeze these coordinates in order. Keeping the graph or doing
    LC(v) realizes the first two choices. A pivot v-w (LC(v), LC(w), LC(v))
    realizes Z while preserving earlier X rows if w is an unfrozen neighbor.
    If v has no such neighbor, its Z row is a sum of already frozen X rows, so
    that choice cannot give a graph. Once all X rows are set, choosing the
    conjugate axes can only change the diagonal, leaving the simple graph unique.

    For the leaf search, the initial graph is leaf-free. Its weight-two stabilizers are on
    twin pairs. Once their endpoints have been frozen, existence of a leaf is
    fixed: a weight-two element generates a leaf exactly when its X coordinate
    is nonzero on just one endpoint. This prunes branches without losing a MER.
    """
    n = len(rows)
    graph = tuple(rows)
    leaf_search_stop = n
    if require_leaf:
        twins = {u for i, j in combinations(range(n), 2)
                 if (rows[i] ^ rows[j]) & ~((1 << i) | (1 << j)) == 0 for u in (i, j)}
        order = sorted(twins) + sorted(set(range(n)) - twins)
        graph = tuple(sum(1 << j for j, v in enumerate(order) if rows[u] & (1 << v)) for u in order)
        leaf_search_stop = len(twins)
    bits = tuple(1 << i for i in range(n))

    @lru_cache(maxsize=40_000)
    def visit(g, first, remaining):
        leaf_ok = not require_leaf or any(row.bit_count() == 1 for row in g)
        if leaf_ok and sum(row.bit_count() for row in g) == 2 * min_edges:
            if bipartite is None or is_bipartite(g) == bipartite:
                return True
        if not remaining:
            return False
        # Skipping a vertex freezes its X choice. Try both nonidentity choices
        # at the next changed vertex. When all twins are frozen, prune leaf-free graphs.
        stop = n if leaf_ok else leaf_search_stop
        for v in range(first, stop):
            for changed in frame_changes(g, v, bits):
                if visit(changed, v + 1, remaining - 1):
                    return True
        return False

    # The short pass finds inexpensive witnesses; n changed coordinates exhaust all frames.
    result = visit(graph, 0, 2) or visit(graph, 0, n)
    visit.cache_clear()
    return result


def check_other_mers(candidate):
    rows, min_edges, h = candidate
    b = find_mer(rows, min_edges, require_leaf=True)
    both = b and h and find_mer(rows, min_edges, require_leaf=True, bipartite=True)
    return b, both, b and not h


def mer_flags(candidate):
    """Collect flags at minimum edge count over the same complete local-frame search."""
    ec, rows, min_edges = candidate
    n = len(rows)
    bits = tuple(1 << i for i in range(n))

    @lru_cache(maxsize=12_000)
    def visit(g, first):
        flags = css_flags(g) if sum(row.bit_count() for row in g) == 2 * min_edges else 0
        for v in range(first, n):
            for changed in frame_changes(g, v, bits):
                flags |= visit(changed, v + 1)
        return flags

    flags = visit(rows, 0)
    visit.cache_clear()
    return ec, flags


def summary(path, n):
    counts = Counter()
    small = {}
    candidates = []
    bipartite_orbits = []
    last_ec = None
    with records(path) as stream:
        for line in stream:
            fields = line.split()
            ec, orbit_size, vertices = map(int, fields[:3])
            min_edges = int(fields[3][1:].split(b",")[0])
            flag, rep = fields[-3:-1]
            if vertices != n or flag not in (b"yes", b"no") or (last_ec is not None and ec != last_ec + 1):
                raise ValueError(f"Unexpected summary format at EC {ec}")
            last_ec = ec
            rows = graph_rows(n, rep)
            degrees = [row.bit_count() for row in rows]
            if sum(degrees) != 2 * min_edges:
                raise ValueError(f"Wrong minimum edge count at EC {ec}")
            h, b = is_bipartite(rows), 1 in degrees
            orbit_h = flag == b"yes"
            orbit_b = orbit_can_have_leaf(rows, b)
            if n >= 4:
                # The last entry of rank index 2 counts two-vertex cuts of rank 1.
                rank_one_pairs = int(fields[-5].strip(b"()").split(b",")[-1])
                if bool(rank_one_pairs) != orbit_b:
                    raise ValueError(f"Twins/leaf and rank-index checks disagree at EC {ec}")
            if h and not orbit_h:
                raise ValueError(f"Bipartite MER in an orbit flagged non-bipartite at EC {ec}")
            counts["orbits"] += 1
            counts["mer_h"] += h
            counts["mer_b"] += b
            counts["mer_h_only"] += h and not b
            counts["mer_b_only"] += b and not h
            counts["mer_both"] += h and b
            counts["mer_either"] += h or b
            counts["mer_neither"] += not (h or b)
            counts["orbit_h"] += orbit_h
            counts["orbit_b"] += orbit_b
            counts["orbit_either"] += orbit_h or orbit_b
            counts["orbit_h_missed_by_mer"] += orbit_h and not h
            counts["orbit_b_missed_by_mer"] += orbit_b and not b
            if orbit_h and not h:
                raise ValueError(f"Additional bipartite-MER search required at EC {ec}")
            if orbit_h:
                bipartite_orbits.append((ec, tuple(rows), min_edges))
            if orbit_b and not b:
                candidates.append((tuple(rows), min_edges, h))
            if 4 <= n <= 9:
                small[ec] = (orbit_size, min_edges, tuple(rows), orbit_h, orbit_b)
    return counts, small, candidates, bipartite_orbits


def isomorphic(a, b):
    if a == b:
        return True
    choices = [[v for v, row in enumerate(b) if row.bit_count() == x.bit_count()] for x in a]
    order = sorted(range(len(a)), key=lambda u: len(choices[u]))
    mapped = {}

    def extend(i, used):
        if i == len(order):
            return True
        u = order[i]
        for v in choices[u]:
            if v in used or any(bool(a[u] & (1 << x)) != bool(b[v] & (1 << y)) for x, y in mapped.items()):
                continue
            mapped[u] = v
            if extend(i + 1, used | {v}):
                return True
            del mapped[u]
        return False

    return extend(0, set())


def verify_full(path, n, small, counts, orbit_flags):
    csv.field_size_limit(100_000_000)
    with records(path) as stream:
        for ec_text, size, _, _, graphs in csv.reader(line.decode("ascii") for line in stream):
            ec = int(ec_text)
            graphs = graphs[2:-2].split("), (")
            if len(graphs) != int(size):
                raise ValueError(f"Orbit size mismatch at EC {ec}")
            min_edges = min(g.count("-") for g in graphs)
            mer_graphs = []
            mers = set()
            any_h = False
            max_leaves = 0
            for graph in graphs:
                rows = graph_rows(n, graph.encode(), base=1)
                degrees = [row.bit_count() for row in rows]
                edges, leaves, h = sum(degrees) // 2, degrees.count(1), is_bipartite(rows)
                if edges == min_edges:
                    mers.add((h, leaves))
                    mer_graphs.append(tuple(rows))
                any_h |= h
                max_leaves = max(max_leaves, leaves)
            # The two catalogues permute a few EC IDs. Match the actual MER
            # up to isomorphism, using orbit size and minimum edge count to filter.
            matching = [k for k, (s, e, rep, _, _) in small.items()
                        if s == int(size) and e == min_edges and any(isomorphic(rep, g) for g in mer_graphs)]
            if len(matching) != 1:
                raise ValueError(f"Ambiguous or missing MER match at full-catalogue EC {ec}")
            summary_ec, = matching
            _, _, _, orbit_h, orbit_b = small.pop(summary_ec)
            if orbit_h:
                flags = 0
                for g in mer_graphs:
                    flags |= css_flags(g)
                if flags != orbit_flags[summary_ec]:
                    raise ValueError(f"CSS tests disagree with full orbit at EC {summary_ec}")
            if any_h != orbit_h or bool(max_leaves) != orbit_b:
                raise ValueError(f"Full orbit disagrees with summary at EC {ec}")
            counts["full_different_ec_ids"] += ec != summary_ec
            counts["full_mer_h_varies"] += len({h for h, leaves in mers}) > 1
            counts["full_mer_b_varies"] += len({bool(leaves) for h, leaves in mers}) > 1
            counts["full_any_mer_b"] += any(leaves for h, leaves in mers)
            counts["full_any_mer_both"] += any(h and leaves for h, leaves in mers)
            counts["full_mer_leaf_count_varies"] += len({leaves for h, leaves in mers}) > 1
            counts["full_any_mer_attains_orbit_max_leaves"] += max(leaves for h, leaves in mers) == max_leaves
    if small:
        raise ValueError(f"Missing {len(small)} full orbits at n={n}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path(tempfile.gettempdir()) / "lcorbits-jl-coverage")
    parser.add_argument("--output", type=Path, help="summary CSV (writes to stdout when omitted)")
    parser.add_argument("--css-matches", type=Path, help="CSV of EC IDs with a matching CSS MER")
    parser.add_argument("--workers", type=int, default=min(6, os.cpu_count() or 1))
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    with urllib.request.urlopen(MANIFEST, timeout=60) as stream:
        manifest = tomllib.load(stream)
    results = []
    matches = []
    for n in range(2, 13):
        key = f"lcorbit{n:02}"
        counts, small, candidates, bipartite_orbits = summary(archive_for(args.cache, manifest[key]), n)
        for label in ("h", "b", "both", "either"):
            counts["any_mer_" + label] = counts["mer_" + label]
        with ProcessPoolExecutor(args.workers) as pool:
            orbit_flags = dict(pool.map(mer_flags, bipartite_orbits, chunksize=4))
            counts["all_mer_h"] = sum(not flags & NONBIPARTITE for flags in orbit_flags.values())
            for field, bit in CSS_COLUMNS.items():
                counts[field] = sum(bool(flags & bit) for flags in orbit_flags.values())
            for ec, flags in orbit_flags.items():
                if flags & (SELF_DUAL | DOUBLY_EVEN):
                    matches.append({"n": n, "ec": ec, **{field: int(bool(flags & bit))
                                   for field, bit in CSS_COLUMNS.items()}})
            for b, both, either in pool.map(check_other_mers, candidates, chunksize=8):
                counts["any_mer_b"] += b
                counts["any_mer_both"] += both
                counts["any_mer_either"] += either
        if small:
            verify_full(archive_for(args.cache, manifest[key + "full"]), n, small, counts, orbit_flags)
            if counts["all_mer_h"] != counts["orbit_h"] - counts["full_mer_h_varies"]:
                raise ValueError(f"Universal MER bipartiteness disagrees with full orbits at n={n}")
            for label in ("b", "both"):
                if counts["any_mer_" + label] != counts["full_any_mer_" + label]:
                    raise ValueError(f"Local-frame search disagrees with full orbits at n={n}")
        row = {field: counts.get(field) for field in FIELDS}
        row["n"] = n
        results.append(row)
        print(f"Checked n={n}: {counts['orbits']} orbits", file=sys.stderr, flush=True)
    destination = args.output.open("w", newline="", encoding="utf-8") if args.output else nullcontext(sys.stdout)
    with destination as out:
        writer = csv.DictWriter(out, FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    if args.css_matches:
        with args.css_matches.open("w", newline="", encoding="utf-8") as out:
            writer = csv.DictWriter(out, ["n", "ec", *CSS_COLUMNS], lineterminator="\n")
            writer.writeheader()
            writer.writerows(matches)


if __name__ == "__main__":
    main()
