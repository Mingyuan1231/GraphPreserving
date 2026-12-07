"""Check the Appendix E basis mappings and count postselected terms."""
import argparse
import csv
import itertools
import json
import re
from pathlib import Path


def b_gate(x, y):
    return x ^ ((y & 1) << 1), y ^ ((x & 1) << 1)


def postselection(manuscript):
    data = Path(__file__).resolve().parents[1] / "data" / "bilocal_mapping.csv"
    with data.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    pairs = []
    for row in rows:
        pairs.extend([(row["input_1"], row["input_2"]), (row["output_1"], row["output_2"])])
        accepted = row["output_2"][1] == row["output_2"][3] == "+"
        target = accepted and row["output_1"] == "++++"
        assert int(row["accepted"]) == accepted
        assert int(row["accepted_target"]) == target
    if manuscript:
        tex = manuscript.read_text(encoding="utf-8")
        full_tables = tex.split(r"\label{tab:b_group_operations_1}", 1)[1]
        printed = re.findall(r"\$\(([+\-]{4}),([+\-]{4})\)\s*\$", full_tables)
        assert printed == pairs, "Mapping differs from the manuscript"

    def decode(pair):
        return tuple(sum((c == "-") << i for i, c in enumerate(label)) for label in pair)
    assert len(pairs) == 512 and len(set(pairs[::2])) == 256
    assert all(b_gate(*decode(x)) == decode(y) for x, y in zip(pairs[::2], pairs[1::2]))
    result = {}
    for n, sites in ((4, (1, 3)), (4, (2, 4)), (5, (2, 5))):
        mask = sum(1 << (i - 1) for i in sites)
        accept, target = [0, 0, 0], [0, 0, 0]
        for x, y in itertools.product(range(1 << n), repeat=2):
            keep, sacrifice = b_gate(x, y)
            if sacrifice & mask == 0:
                k = int(bool(x)) + int(bool(y))
                accept[k] += 1
                target[k] += int(keep == 0)
        result[f"{n} qubits, checks {sites}"] = {"accepted": accept, "target_and_accepted": target}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manuscript", nargs="?", type=Path, help="also compare with the manuscript TeX file")
    print(json.dumps(postselection(parser.parse_args().manuscript), indent=2))
