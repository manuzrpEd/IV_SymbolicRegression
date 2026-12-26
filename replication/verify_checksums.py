"""Check, or write, `replication/checksums.sha256`: the SHA-256 of every committed result file.

    python replication/verify_checksums.py           # check every file listed; exit code 1 if one differs or is missing
    python replication/verify_checksums.py --write   # rewrite the list from the committed result files

The hashes are of the files with LF line endings, as git stores them, so that a copy checks the same on any system:
a clone on Windows (where git's default conversion gives CRLF endings), a clone on Linux or macOS, or a download of
the repository archive. For the text files (`*.jsonl`, `*.json`, `*.md`) every CRLF is read as LF before hashing;
the PNG figures are hashed as they are. On a copy with LF endings `sha256sum -c replication/checksums.sha256` gives
the same answer.

The files are those that `replication/clear_results.py` lists (every `*.jsonl`, `*.json`, `*.md` and `*.png` directly
under a folder `experiments/phase*`) that are committed (`git ls-files`), so that the records of a job that is still
writing are left out; they include the compressed records of Phase 41, `mc.jsonl.gz`, which is hashed as it is. To
them the list adds the records and reports of Phase 40, which lie in subfolders (`EXTRA`); `clear_results.py` does not
remove those.
"""

from __future__ import annotations

import argparse
import hashlib
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
LIST = ROOT / "replication" / "checksums.sha256"
TEXT = {".jsonl", ".json", ".md"}
EXTRA = [
    "experiments/phase40/dev/pooled.jsonl",
    "experiments/phase40/dev/records_37.jsonl",
    "experiments/phase40/dev/records_38.jsonl",
    "experiments/phase40/dev/region_se.md",
    "experiments/phase40/dev/report.md",
    "experiments/phase40/size/records.jsonl",
    "experiments/phase40/size/report.md",
]

sys.path.insert(0, str(ROOT / "replication"))
from clear_results import result_files  # noqa: E402


def digest(path: Path) -> str:
    data = path.read_bytes()
    if path.suffix in TEXT:
        data = data.replace(b"\r\n", b"\n")
    return hashlib.sha256(data).hexdigest()


def committed(paths: list[str]) -> list[str]:
    out = subprocess.run(["git", "ls-files", "--", *paths], cwd=ROOT, capture_output=True, text=True, check=True).stdout
    return sorted(set(out.split()), key=lambda s: s.encode())


def write() -> None:
    names = committed([p.relative_to(ROOT).as_posix() for p in result_files()] + EXTRA)
    LIST.write_text("".join(f"{digest(ROOT / n)} *{n}\n" for n in names), encoding="ascii", newline="\n")
    print(f"{len(names)} files -> {LIST.relative_to(ROOT)}")


def check() -> int:
    bad = 0
    lines = [ln for ln in LIST.read_text(encoding="ascii").splitlines() if ln.strip()]
    for ln in lines:
        h, name = ln.split(maxsplit=1)
        name = name.lstrip("*")
        p = ROOT / name
        if not p.exists():
            print(f"MISSING {name}")
            bad += 1
        elif digest(p) != h:
            print(f"DIFFERS {name}")
            bad += 1
    print(f"{len(lines) - bad} of {len(lines)} files match")
    return 1 if bad else 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--write", action="store_true", help="rewrite the list from the committed result files")
    a = ap.parse_args()
    if a.write:
        write()
    else:
        sys.exit(check())
