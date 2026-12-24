"""Apply the two frozen research rules to two columns of comparable expression values.
Requires only Python 3. Input CSV headers: feature,first,second. One row per gene.
Use paired specimens from a single processing pipeline. Zero is a measurement.
Missing features, unparseable values and duplicate IDs are errors. No patient data included.
Run: python score_pair.py pair.csv [Supplementary_Data_1_RNA_rules.csv]
"""
import csv
import math
import sys
from pathlib import Path

def read_csv(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    out = {}
    for row in rows:
        name = row["feature"]
        if not name or name in out:
            raise ValueError("Blank or non-unique feature identifier")
        out[name] = row
    return out

def score(pair, rules):
    """The first specimen wins for a positive margin and the second for a negative one."""
    if len(rules) != 118 or set(pair) != set(rules):
        raise ValueError("Use exactly the 118 named features from the coefficient table")
    diffs = {}
    for name, row in pair.items():
        left, right = float(row["first"]), float(row["second"])
        if not (math.isfinite(left) and math.isfinite(right)):
            raise ValueError("Non-finite expression for " + name)
        diffs[name] = (left > right) - (left < right)
    result = {}
    for target in ("ARID1A", "PIK3CA"):
        v = math.fsum(float(row[target + "_weight"]) * diffs[name] for name, row in rules.items())
        if not math.isfinite(v):
            raise ValueError("Non-finite coefficient")
        result[target] = (1 if v > 1e-12 else (-1 if v < -1e-12 else 0), v)
    return result

if __name__ == "__main__":
    if len(sys.argv) not in (2, 3):
        sys.exit("Usage: python score_pair.py pair.csv [coefficients.csv]")
    parameters = sys.argv[2] if len(sys.argv) == 3 else Path(__file__).with_name("Supplementary_Data_1_RNA_rules.csv")
    for gene, (sign, value) in score(read_csv(sys.argv[1]), read_csv(parameters)).items():
        print(gene, {1: "first", -1: "second", 0: "tie"}[sign], format(value, ".12g"))
