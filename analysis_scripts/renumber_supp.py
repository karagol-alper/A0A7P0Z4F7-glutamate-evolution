"""Renumber supplementary tables and figures into order of first citation.

Supplementary figures are also relabelled from the R-series to the conventional
S-series, since they live in the Supplementary Information.
"""
import re
import sys

# old -> new, derived from the order of first citation in the main text
TABLE_MAP = {1: 1, 12: 2, 2: 3, 3: 4, 11: 5, 5: 6, 4: 7,
             6: 8, 8: 9, 10: 10, 14: 11, 7: 12, 9: 13, 13: 14}
FIGURE_MAP = {3: 1, 1: 2, 2: 3}       # Figure R3 -> S1, R1 -> S2, R2 -> S3

assert sorted(TABLE_MAP.values()) == list(range(1, 15))
assert sorted(FIGURE_MAP.values()) == [1, 2, 3]

FILES = sys.argv[1:]

TBL = re.compile(r"\b(Tables?|table)\s+S(\d+)\b")
TBL_BARE = re.compile(r"\bS(\d+)\b")          # only used inside an explicit list context
FIG = re.compile(r"\b(Figures?|figure)\s+R(\d+)([a-d]?)\b")

for path in FILES:
    s = open(path).read()
    orig = s

    # tables: "Table S7", "Tables S4 and S5", "Supplementary Table S12"
    def tbl_sub(m):
        old = int(m.group(2))
        if old not in TABLE_MAP:
            raise SystemExit(f"{path}: unknown table S{old}")
        return f"{m.group(1)} @T{TABLE_MAP[old]}@"
    s = TBL.sub(tbl_sub, s)

    # "Tables S4 and S5" leaves a trailing bare "S5" after the first is consumed
    def bare_sub(m):
        old = int(m.group(1))
        return f"@T{TABLE_MAP[old]}@" if old in TABLE_MAP else m.group(0)
    s = re.sub(r"(@T\d+@\s+and\s+)S(\d+)\b",
               lambda m: m.group(1) + bare_sub(re.match(r"S(\d+)", "S" + m.group(2))), s)
    s = re.sub(r"(@T\d+@,\s*)S(\d+)\b",
               lambda m: m.group(1) + bare_sub(re.match(r"S(\d+)", "S" + m.group(2))), s)

    # figures
    def fig_sub(m):
        old = int(m.group(2))
        if old not in FIGURE_MAP:
            raise SystemExit(f"{path}: unknown figure R{old}")
        return f"{m.group(1)} @F{FIGURE_MAP[old]}@{m.group(3)}"
    s = FIG.sub(fig_sub, s)

    s = re.sub(r"@T(\d+)@", lambda m: f"S{m.group(1)}", s)
    s = re.sub(r"@F(\d+)@", lambda m: f"S{m.group(1)}", s)

    if s != orig:
        open(path, "w").write(s)
        print(f"{path}: renumbered")
    else:
        print(f"{path}: unchanged")
