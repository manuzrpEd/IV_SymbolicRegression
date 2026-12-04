"""Download the public data files of the applications (README §8.3) into data/ (git-ignored).

    python experiments/fetch_data.py            # all files; skips what is already there
    python experiments/fetch_data.py --only ak   # or --only engel, enigh, oj

- ak91.dta: the Mastering 'Metrics extract of Angrist & Krueger (1991), from masteringmetrics.com (329,509 men).
- engel95.csv: the `Engel95` data frame of the R package `np` (CRAN, GPL): Blundell, Chen & Kristensen's (2007)
  FES 1995 sample, 1,655 couples. The CRAN source tarball is downloaded, np/data/Engel95.rda extracted and read
  with pyreadr. If the pinned version has left CRAN, pass --np-version with the current one.

- enigh2022.csv: the household summary table (`concentradohogar`) of Mexico's national household income and
  expenditure survey, ENIGH 2022 (new series), from INEGI's open microdata: 90,102 households. The zip is downloaded
  and the table's columns that the application uses are kept.
- orangejuice_yx.csv, orangejuice_storedemo.csv: the `orangeJuice` data of the R package `bayesm` (CRAN, GPL):
  Montgomery's (1997) weekly store-level sales of 11 refrigerated orange-juice products at Dominick's Finer Foods.
  The object is a list of two data frames, which pyreadr does not read; the `rdata` package does.

No file is redistributed with this repository; all are third-party data under their own terms.
"""

from __future__ import annotations

import argparse
import tarfile
import urllib.request
from pathlib import Path

DATA = Path(__file__).parent.parent / "data"
AK_URL = "https://www.masteringmetrics.com/wp-content/uploads/2015/02/ak91.dta"
NP_VERSION = "0.70-5"
BAYESM_VERSION = "3.1-7"
ENIGH_URL = "https://www.inegi.org.mx/contenidos/programas/enigh/nc/2022/microdatos/enigh2022_ns_concentradohogar_csv.zip"
ENIGH_COLUMNS = ["folioviv", "foliohog", "upm", "est_dis", "factor", "tam_loc", "clase_hog", "sexo_jefe", "edad_jefe", "educa_jefe",
                 "tot_integ", "menores", "ocupados", "ing_cor", "ingtrab", "sueldos", "gasto_mon", "ali_dentro", "ali_fuera",
                 "vesti_calz", "energia", "publico", "combus", "comunica", "esparci", "salud", "educa_espa", "cuida_pers"]


def fetch(url: str, dest: Path) -> None:
    print(f"downloading {url}", flush=True)
    with urllib.request.urlopen(url, timeout=120) as r, dest.open("wb") as f:
        f.write(r.read())


def fetch_ak() -> None:
    dest = DATA / "ak91.dta"
    if dest.exists():
        print(f"{dest} exists")
        return
    fetch(AK_URL, dest)


def fetch_engel(version: str) -> None:
    dest = DATA / "engel95.csv"
    if dest.exists():
        print(f"{dest} exists")
        return
    import pyreadr

    tgz = DATA / f"np_{version}.tar.gz"
    if not tgz.exists():
        try:
            fetch(f"https://cran.r-project.org/src/contrib/np_{version}.tar.gz", tgz)
        except Exception:  # older versions move to the archive
            fetch(f"https://cran.r-project.org/src/contrib/Archive/np/np_{version}.tar.gz", tgz)
    with tarfile.open(tgz) as tar:
        member = tar.getmember("np/data/Engel95.rda")
        member.name = "Engel95.rda"
        tar.extract(member, DATA)
    df = pyreadr.read_r(str(DATA / "Engel95.rda"))["Engel95"]
    df.to_csv(dest, index=False)
    print(f"wrote {dest}: {df.shape[0]} rows, columns {list(df.columns)}")


def cran_tarball(package: str, version: str) -> Path:
    tgz = DATA / f"{package}_{version}.tar.gz"
    if not tgz.exists():
        try:
            fetch(f"https://cran.r-project.org/src/contrib/{package}_{version}.tar.gz", tgz)
        except Exception:  # older versions move to the archive
            fetch(f"https://cran.r-project.org/src/contrib/Archive/{package}/{package}_{version}.tar.gz", tgz)
    return tgz


def fetch_oj(version: str) -> None:
    dest = DATA / "orangejuice_yx.csv"
    if dest.exists():
        print(f"{dest} exists")
        return
    import rdata

    with tarfile.open(cran_tarball("bayesm", version)) as tar:
        member = tar.getmember("bayesm/data/orangeJuice.rda")
        member.name = "orangeJuice.rda"
        tar.extract(member, DATA)
    oj = rdata.read_rda(str(DATA / "orangeJuice.rda"))["orangeJuice"]
    oj["yx"].to_csv(dest, index=False)
    oj["storedemo"].to_csv(DATA / "orangejuice_storedemo.csv", index=False)
    print(f"wrote {dest}: {oj['yx'].shape[0]} rows, columns {[str(c) for c in oj['yx'].columns]}")


def fetch_enigh() -> None:
    dest = DATA / "enigh2022.csv"
    if dest.exists():
        print(f"{dest} exists")
        return
    import zipfile

    import pandas as pd

    zpath = DATA / "enigh2022_ns_concentradohogar_csv.zip"
    if not zpath.exists():
        fetch(ENIGH_URL, zpath)
    with zipfile.ZipFile(zpath) as z, z.open("concentradohogar.csv") as f:
        df = pd.read_csv(f, encoding="utf-8-sig", dtype={"folioviv": str, "upm": str, "est_dis": str})
    df[ENIGH_COLUMNS].to_csv(dest, index=False)
    print(f"wrote {dest}: {len(df)} households, {len(ENIGH_COLUMNS)} columns")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--only", choices=["ak", "engel", "enigh", "oj"])
    parser.add_argument("--np-version", default=NP_VERSION)
    parser.add_argument("--bayesm-version", default=BAYESM_VERSION)
    args = parser.parse_args()
    DATA.mkdir(exist_ok=True)
    if args.only in (None, "ak"):
        fetch_ak()
    if args.only in (None, "engel"):
        fetch_engel(args.np_version)
    if args.only in (None, "enigh"):
        fetch_enigh()
    if args.only in (None, "oj"):
        fetch_oj(args.bayesm_version)


if __name__ == "__main__":
    main()
