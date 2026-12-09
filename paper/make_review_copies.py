r"""Writes the sources of the anonymous review copies from the paper and the supplement.

    python paper/make_review_copies.py     # -> paper/review-anon.tex, paper/review-anon-supp.tex

The copies differ from main.tex and supplement.tex in the author, the date line (which names the earlier title), the
address of the repository, and the commit hashes: the macro \commit of preamble.tex prints "commit <hash>" in the
paper and "a public commit" in the copies. Nothing else is changed; the sections are the same files. Build the
paper first (paper\build.cmd), then each copy with pdflatex, bibtex and pdflatex twice, and copy the PDFs to
review/paper-anonymous.pdf and review/supplement-anonymous.pdf. The script ends with a check that no identifying
string is left in the copies or in the sections they read.
"""
from __future__ import annotations

import re
from pathlib import Path

HERE = Path(__file__).parent
URL = r"\url{https://github.com/manuzrpEd/IV_SymbolicRegression}"
IDENTIFYING = ("sanchez", "manuzrp", "orcid", "github.com")  # compared without case
EARLIER_TITLE = "Discovering Structural Equations"  # compared with case: the introduction uses the words in a sentence


def anonymize(src: str, name: str) -> str:
    s = (HERE / src).read_text(encoding="utf-8")
    s, k = re.subn(r"\\author\{.*\}\}\n", lambda m: "\\author{Anonymous (review copy)}\n", s)
    assert k == 1, (src, "author")
    date = re.search(r"\\date\{This version: (\d+ \w+ \d{4})", s).group(1)
    s, k = re.subn(r"\\date\{.*\}\n", lambda m: "\\date{" + date + "}\n", s)
    assert k == 1, (src, "date")
    s = s.replace(URL, "[URL withheld in this review copy]")
    assert s.count("\\input{preamble}") == 1
    s = s.replace("\\input{preamble}", "\\newcommand{\\commit}[1]{a public commit}\n\\input{preamble}")
    (HERE / name).write_text(s, encoding="utf-8")
    return s


if __name__ == "__main__":
    texts = {n: anonymize(src, n) for src, n in (("main.tex", "review-anon.tex"), ("supplement.tex", "review-anon-supp.tex"))}
    sections = {p.name: p.read_text(encoding="utf-8") for p in (HERE / "sections").glob("*.tex")}
    sections["preamble.tex"] = (HERE / "preamble.tex").read_text(encoding="utf-8")
    bad = [(n, w) for n, t in {**texts, **sections}.items() for w in IDENTIFYING if w in t.lower()]
    bad += [(n, EARLIER_TITLE) for n, t in {**texts, **sections}.items() if EARLIER_TITLE in t]
    hashes = [(n, h) for n, t in sections.items() if n != "preamble.tex" for h in re.findall(r"\\code\{([0-9a-f]{7,40})\}", t)]
    assert not bad, bad
    assert not hashes, hashes
    print("written:", ", ".join(texts), "- no identifying string and no commit hash outside \\commit")
