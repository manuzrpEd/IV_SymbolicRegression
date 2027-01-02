r"""Writes the sources of the anonymous review copies from the paper and the supplement.

    python paper/make_review_copies.py     # -> paper/review-anon.tex, paper/review-anon-supp.tex

The copies differ from main.tex and supplement.tex in the author, the date line (which names an earlier title), the
address of the repository, the commit hashes (the macro \commit of preamble.tex prints "commit <hash>" in the paper
and "a public commit" in the copies), and one clause of the acknowledgements, which says that the proofs were read
by fresh-context instances before and after the first draft. Nothing else is changed; the sections are the same files.
Build the paper first (paper\build.cmd), then each copy with pdflatex, bibtex and pdflatex twice, and copy the PDFs to
review/paper-anonymous.pdf and review/supplement-anonymous.pdf. The script ends with checks that no identifying
string, no commit hash outside \commit, no word that says the paper was reviewed before, no [RESULTS ...]
placeholder and no \pending{...} marker (a sentence that waits for a computation) is left in the copies or in the
sections and tables they read; it writes nothing that fails them.
"""
from __future__ import annotations

import re
from pathlib import Path

HERE = Path(__file__).parent
URL = r"\url{https://github.com/manuzrpEd/IV_SymbolicRegression}"
IDENTIFYING = ("sanchez", "manuzrp", "orcid", "github.com")  # compared without case
EARLIER_TITLES = ("Discovering Structural Equations",  # compared with case: the introduction uses the words in a sentence
                  "Selecting Formulas for Structural Functions")
ACK_PUBLIC = ("; two fresh-context instances read the proofs as referees before the first draft, and later rounds of "
              "fresh-context instances re-reviewed them, with their deterministic steps machine-checked in Lean.")
ACK_REVIEW = "; the deterministic steps of the proofs are machine-checked in Lean."
# Words that would tell a reader of a copy that the paper was reviewed or revised before (compared without case).
# Legitimate uses in the sources ("rounds of refinement", "not revised after the test", "This version does not
# depend on how a form is written", natbib's [round] option) do not match.
REVIEW_WORDS = re.compile(r"\b(referees?|reviewers?|first version|earlier version|previous version|this revision|"
                          r"earlier draft|rounds? of (?:review|referee|fresh)|round \d)\b", re.I)
PLACEHOLDER = "[RESULTS"
PENDING = "\\pending{"  # defined in preamble.tex, where it prints nothing


def anonymize(src: str) -> str:
    s = (HERE / src).read_text(encoding="utf-8")
    s, k = re.subn(r"\\author\{.*\}\}\n", lambda m: "\\author{Anonymous (review copy)}\n", s)
    assert k == 1, (src, "author")
    date = re.search(r"\\date\{This version: (\d+ \w+ \d{4})", s).group(1)
    s, k = re.subn(r"\\date\{.*\}\n", lambda m: "\\date{" + date + "}\n", s)
    assert k == 1, (src, "date")
    s = s.replace(URL, "[URL withheld in this review copy]")
    s = s.replace(ACK_PUBLIC, ACK_REVIEW)  # the clause of the record's acknowledgements; the paper's has none
    assert s.count("\\input{preamble}") == 1
    return s.replace("\\input{preamble}", "\\newcommand{\\commit}[1]{a public commit}\n\\input{preamble}")


if __name__ == "__main__":
    texts = {n: anonymize(src) for src, n in (("main.tex", "review-anon.tex"), ("supplement.tex", "review-anon-supp.tex"))}
    sections = {p.name: p.read_text(encoding="utf-8") for p in (HERE / "sections").glob("*.tex")}
    sections["preamble.tex"] = (HERE / "preamble.tex").read_text(encoding="utf-8")
    tables = {"tables/" + p.name: p.read_text(encoding="utf-8") for p in (HERE / "tables").glob("*.tex")}
    everything = {**texts, **sections, **tables}
    bad = [(n, w) for n, t in everything.items() for w in IDENTIFYING if w in t.lower()]
    bad += [(n, w) for n, t in everything.items() for w in EARLIER_TITLES if w in t]
    hashes = [(n, h) for n, t in everything.items() if n != "preamble.tex" for h in re.findall(r"\\code\{([0-9a-f]{7,40})\}", t)]
    review = [(n, m.group(0)) for n, t in everything.items() for m in REVIEW_WORDS.finditer(t)]
    placeholders = [n for n, t in everything.items() if PLACEHOLDER in t]
    pending = [n for n, t in everything.items() if n != "preamble.tex" and PENDING in t]
    assert not bad, bad
    assert not hashes, hashes
    assert not review, review
    assert not placeholders, ("placeholders left", placeholders)
    assert not pending, ("\\pending markers left", pending)
    for n, t in texts.items():
        (HERE / n).write_text(t, encoding="utf-8")
    print("written:", ", ".join(texts), "- no identifying string, no commit hash outside \\commit, no review wording,"
          " no placeholder")
