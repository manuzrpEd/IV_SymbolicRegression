"""Bring the table map of REPLICATION.md (§7, "The paper" and "Its supplement") in line with a new build of the paper.

    python replication/table_map_numbers.py            # report what would change
    python replication/table_map_numbers.py --write    # rewrite REPLICATION.md

Run it after `paper/build.cmd` when tables or sections were added, moved or removed. It reads the numbers of the labels
from `paper/main.aux` and `paper/supplement.aux` and, in REPLICATION.md:

- gives every row `| Table N (`tab:label`: ...` and `| Figure N (`fig:label`: ...` of the two maps the number of its
  label, moves a row to the map of the document that now has the label, and sorts the rows of each map by number, tables first and then figures (a
  row without a label stays after the row it followed);
- gives every `Section N (`sec:label`...` of the two paragraphs that list the sections the number of its label.

It lists the rows whose label is in neither document (the table was removed: delete the row by hand) and the table and
figure labels of the documents that have no row (add one by hand). Numbers quoted elsewhere in the prose are not
touched. It keeps the line endings of the file.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DOC = ROOT / "REPLICATION.md"
ROW = re.compile(r"^\| (Table|Figure) (S?\d+) \(`((?:tab|fig):[^`]+)`")
SEC = re.compile(r"Section (S?[\d.]+) \(`((?:sec|app):[^`]+)`")


def labels(aux: Path) -> dict:
    out = {}
    for m in re.finditer(r"\\newlabel\{([^}]+)\}\{\{([^}]*)\}", aux.read_text(encoding="utf-8", errors="replace")):
        out.setdefault(m.group(1), m.group(2))
    return out


def number(s: str) -> float:
    return float(s.lstrip("S"))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    main_l, supp_l = labels(ROOT / "paper" / "main.aux"), labels(ROOT / "paper" / "supplement.aux")
    raw = DOC.read_bytes()
    crlf = b"\r\n" in raw
    L = raw.decode("utf-8").replace("\r\n", "\n").split("\n")
    i_main, i_supp, i_rec = L.index("**The paper**"), L.index("**Its supplement**"), L.index("**The record**")

    def blocks(lo: int, hi: int):
        """The rows of a map as groups: a labelled row with the unlabelled rows after it; the lines before the first row."""
        first = next(i for i in range(lo, hi) if L[i].startswith("|---"))
        end = next((i for i in range(first + 1, hi) if not L[i].startswith("|")), hi)  # the map ends at its first line that is not a row
        head, groups, rows, tail = L[lo:first + 1], [], L[first + 1:end], L[end:hi]
        for r in rows:
            if ROW.match(r) or not groups:
                groups.append([r])
            else:
                groups[-1].append(r)
        return head, groups, tail

    hm, gm, tm = blocks(i_main, i_supp)
    hs, gs, ts = blocks(i_supp, i_rec)
    new_m, new_s, gone, changed, seen = [], [], [], 0, set()
    for home, g in [("m", g) for g in gm] + [("s", g) for g in gs]:
        m = ROW.match(g[0])
        if not m:
            (new_m if home == "m" else new_s).append((-1.0, g))
            continue
        kind, old, lab = m.groups()
        seen.add(lab)
        where = "m" if lab in main_l else "s" if lab in supp_l else None
        if where is None:
            gone.append(g[0][:90])
            (new_m if home == "m" else new_s).append((number(old), g))
            continue
        new = (main_l if where == "m" else supp_l)[lab]
        if new != old or where != home:
            changed += 1
            print(f"{kind} {old} -> {new} ({lab}){'' if where == home else ', moved to the other map'}")
        g = [g[0].replace(f"| {kind} {old} (", f"| {kind} {new} (", 1)] + g[1:]
        # the unlabelled rows of the main map (the numbers in the text) stay in it
        if home == "m" and where == "s" and len(g) > 1:
            new_m.append((1e6, g[1:]))
            g = g[:1]
        (new_m if where == "m" else new_s).append((number(new) + (1000.0 if kind == "Figure" else 0.0), g))
    for doc, ls in (("the paper", main_l), ("the supplement", supp_l)):
        for lab in ls:
            if lab.startswith(("tab:", "fig:")) and lab not in seen:
                print(f"no row for {lab} ({ls[lab]}) of {doc}")
    for g in gone:
        print(f"label in neither document: {g}")
    order = lambda x: sorted(x, key=lambda t: t[0])  # noqa: E731  (stable: equal keys keep their order)
    body = L[:i_main] + hm + [r for _, g in order(new_m) for r in g] + tm + hs + [r for _, g in order(new_s) for r in g] + ts + L[i_rec:]

    def renumber(line: str, ls: dict) -> str:
        def sec(m: re.Match) -> str:
            nonlocal changed
            new = ls.get(m.group(2))
            if new is None or new == m.group(1):
                return m.group(0)
            changed += 1
            return m.group(0).replace(f"Section {m.group(1)} ", f"Section {new} ", 1)

        return SEC.sub(sec, line)

    for i, line in enumerate(body):
        if line.startswith("The paper (`paper/main.tex`"):
            body[i] = renumber(line, main_l)
        elif line.startswith("Its supplement (`paper/supplement.tex`"):
            body[i] = renumber(line, supp_l)
    print(f"{changed} numbers differ")
    if a.write:
        s = "\n".join(body)
        DOC.write_bytes((s.replace("\n", "\r\n") if crlf else s).encode("utf-8"))
        print("REPLICATION.md rewritten")


if __name__ == "__main__":
    main()
