"""Download the public files of the application of Phase 45 into data/ (git-ignored): five waves of Mexico's household
income and expenditure survey and the consumer price indices of 55 cities.

    python experiments/fetch_waves.py             # all files; skips what is already there
    python experiments/fetch_waves.py --only waves | prices
    python experiments/fetch_waves.py --structure # the columns and the row count of each wave; reads no outcome

- enigh{2016,2018,2020,2024}.csv: the household summary table (`concentradohogar`) of ENIGH, new series, from INEGI's open
  microdata, with the columns of `fetch_data.ENIGH_COLUMNS` (the 2022 wave, `enigh2022.csv`, is written by
  `fetch_data.py` and is not written again). The address of a wave is that of 2022 with the year changed. The state of a
  household is the first two digits of `folioviv` in every wave (checked against `ubica_geo` on all rows of the five waves).
- inpc_cities.csv: monthly consumer price indices (base second half of July 2018 = 100) of the 55 cities of INEGI's INPC,
  January 2016 to December 2024: the general index and the index of food (`1.1. Alimentos` of the classification by object
  of expenditure). They come from the export of INEGI's price-index application (`Exportacion.aspx`), which needs no
  token or account; the series numbers below were read from the application's tree of the structure "Por ciudad"
  (112001700060) on 2026-12-30 (the food series of a city is its general series + 2). INEGI's API of indicators, the
  documented route, needs a personal token and is not used. The state indices that INEGI publishes (structure
  112001700070) begin in January 2018, so they do not cover the 2016 wave; 46 of the 55 cities do.
- inpc_state_wave.csv: per state and wave, the mean over August to November of the wave's year (the months of the
  survey's fieldwork) of the mean over the state's cities of the log index: `log_general`, `log_food`. The metropolitan
  area of Mexico City is the city of the states 09 (Ciudad de México) and 15 (México, beside its own two cities).
  Nine cities that entered the index in July 2018 (Atlacomulco, Cancún, Coatzacoalcos, Esperanza, Izúcar de Matamoros,
  Pachuca, Saltillo, Tuxtla Gutiérrez, Zacatecas) have no index before; they are left out of every wave, so that a
  state's index is that of the same cities in the five waves. Every state keeps at least one city (46 cities in all).

No file is redistributed with this repository; all are third-party data under their own terms.
"""

from __future__ import annotations

import argparse
import csv
import io
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path

DATA = Path(__file__).parent.parent / "data"
WAVES = (2016, 2018, 2020, 2022, 2024)
ENIGH_URL = "https://www.inegi.org.mx/contenidos/programas/enigh/nc/{y}/microdatos/enigh{y}_ns_concentradohogar_csv.zip"
ENIGH_COLUMNS = ["folioviv", "foliohog", "upm", "est_dis", "factor", "tam_loc", "clase_hog", "sexo_jefe", "edad_jefe", "educa_jefe",
                 "tot_integ", "menores", "ocupados", "ing_cor", "ingtrab", "sueldos", "gasto_mon", "ali_dentro", "ali_fuera",
                 "vesti_calz", "energia", "publico", "combus", "comunica", "esparci", "salud", "educa_espa", "cuida_pers"]  # = fetch_data.ENIGH_COLUMNS
EXPORT_URL = "https://www.inegi.org.mx/app/indicesdeprecios/Exportacion.aspx?INPtipoExporta=CSV"
STRUCTURE = "112001700060"  # "Por ciudad"
FOOD_OFFSET = 2  # series of `1.1. Alimentos` = series of the general index + 2, in every city
MONTHS = ("Ago", "Sep", "Oct", "Nov")  # the fieldwork of the survey
AGENT = {"User-Agent": "Mozilla/5.0"}
# city: (states, series of the general index)
CITIES = {
    "Area Metropolitana de la Cd. de Mexico": (("09", "15"), 870982), "Acapulco": (("12",), 871518), "Aguascalientes": (("01",), 871948),
    "Atlacomulco": (("15",), 872378), "Campeche": (("04",), 872808), "Cancun": (("23",), 873238), "Cd. Acuna": (("05",), 873668),
    "Cd. Jimenez": (("08",), 874098), "Cd. Juarez": (("08",), 874528), "Chetumal": (("23",), 874958), "Chihuahua": (("08",), 875388),
    "Coatzacoalcos": (("30",), 875818), "Colima": (("06",), 876248), "Cordoba": (("30",), 876678), "Cortazar": (("11",), 877108),
    "Cuernavaca": (("17",), 877538), "Culiacan": (("25",), 877968), "Durango": (("10",), 878398), "Esperanza": (("26",), 878828),
    "Fresnillo": (("32",), 879258), "Guadalajara": (("14",), 879688), "Hermosillo": (("26",), 880224), "Huatabampo": (("26",), 880654),
    "Iguala": (("12",), 881084), "Izucar de Matamoros": (("21",), 881514), "Jacona": (("16",), 881944), "La Paz": (("03",), 882374),
    "Leon": (("11",), 882804), "Matamoros": (("28",), 883234), "Merida": (("31",), 883664), "Mexicali": (("02",), 884094),
    "Monclova": (("05",), 884524), "Monterrey": (("19",), 884954), "Morelia": (("16",), 885490), "Oaxaca": (("20",), 885920),
    "Pachuca": (("13",), 886350), "Puebla": (("21",), 886780), "Queretaro": (("22",), 887210), "Saltillo": (("05",), 887640),
    "San Andres Tuxtla": (("30",), 888070), "San Luis Potosi": (("24",), 888500), "Tampico": (("28",), 888930), "Tapachula": (("07",), 889360),
    "Tehuantepec": (("20",), 889790), "Tepatitlan": (("14",), 890220), "Tepic": (("18",), 890650), "Tijuana": (("02",), 891080),
    "Tlaxcala": (("29",), 891510), "Toluca": (("15",), 891940), "Torreon": (("05",), 892370), "Tulancingo": (("13",), 892800),
    "Tuxtla Gutierrez": (("07",), 893230), "Veracruz": (("30",), 893660), "Villahermosa": (("27",), 894090), "Zacatecas": (("32",), 894520),
}


def fetch(url: str, dest: Path) -> None:
    print(f"downloading {url}", flush=True)
    with urllib.request.urlopen(urllib.request.Request(url, headers=AGENT), timeout=300) as r, dest.open("wb") as f:
        f.write(r.read())


def zip_of(year: int) -> Path:
    z = DATA / f"enigh{year}_ns_concentradohogar_csv.zip"
    if not z.exists():
        fetch(ENIGH_URL.format(y=year), z)
    return z


def fetch_waves() -> None:
    import pandas as pd

    for y in WAVES:
        dest = DATA / f"enigh{y}.csv"
        if dest.exists():
            print(f"{dest} exists")
            continue
        with zipfile.ZipFile(zip_of(y)) as z, z.open("concentradohogar.csv") as f:
            df = pd.read_csv(f, encoding="utf-8-sig", dtype={"folioviv": str, "upm": str, "est_dis": str}, low_memory=False)
        df[ENIGH_COLUMNS].to_csv(dest, index=False)
        print(f"wrote {dest}: {len(df)} households, {len(ENIGH_COLUMNS)} columns")


def structure() -> None:
    """Columns and rows of each wave: no value of any outcome is read."""
    for y in WAVES:
        with zipfile.ZipFile(zip_of(y)) as z, z.open("concentradohogar.csv") as f:
            t = io.TextIOWrapper(f, encoding="utf-8-sig")
            r = csv.reader(t)
            head = next(r)
            i, j = head.index("folioviv"), head.index("ubica_geo")
            n = same = 0
            width = set()
            for row in r:
                n += 1
                width.add(len(row[j]))
                same += row[i][:2] == row[j][:2]
        print(f"{y}: {n} households, {len(head)} columns, missing of the columns used: {[c for c in ENIGH_COLUMNS if c not in head]}, "
              f"digits of ubica_geo {sorted(width)}, state of folioviv = state of ubica_geo in {same} rows")


def export(series: list[int], first: int, last: int) -> list[list[str]]:
    form = dict(_anioI=str(first), _anioF=str(last), _orient="vertical", _meta="0", _tipo="Niveles", _info="Índices", _formato="CSV",
                _series="e|" + ",".join(map(str, series)), idEstructura=STRUCTURE, cuadro=STRUCTURE, cvEstructura=STRUCTURE, esquema="INP", pf="inp", titulo="", st="")
    req = urllib.request.Request(EXPORT_URL, data=urllib.parse.urlencode(form).encode(), headers=AGENT)
    raw = urllib.request.urlopen(req, timeout=300).read().decode("latin-1")
    rows = list(csv.reader(io.StringIO(raw)))
    h = next(k for k, r in enumerate(rows) if r and r[0] == "Fecha")
    if [int(c) for c in rows[h][1:]] != list(series):
        raise RuntimeError("the export did not return the series asked for")
    return [r for r in rows[h + 1:] if len(r) == len(rows[h]) and r[0]]


def fetch_prices() -> None:
    import numpy as np

    dest, table = DATA / "inpc_cities.csv", DATA / "inpc_state_wave.csv"
    if not dest.exists():
        print(f"downloading the indices of {len(CITIES)} cities from {EXPORT_URL}", flush=True)
        series = [s + k for _, s in CITIES.values() for k in (0, FOOD_OFFSET)]
        data = export(series, WAVES[0], WAVES[-1])
        with dest.open("w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["month", "city", "general", "food"])
            for r in data:
                for k, c in enumerate(CITIES):
                    w.writerow([r[0], c, r[1 + 2 * k], r[2 + 2 * k]])
        print(f"wrote {dest}: {len(data)} months, {len(CITIES)} cities")
    else:
        print(f"{dest} exists")
    rows = list(csv.DictReader(dest.open(encoding="utf-8")))
    absent = lambda v: v.strip() in ("", "N/E")  # noqa: E731
    short = sorted({r["city"] for r in rows if absent(r["general"]) or absent(r["food"])})
    print(f"cities without an index in some month of {WAVES[0]}-{WAVES[-1]}, left out of every wave: {short}")
    rows = [r for r in rows if r["city"] not in short]
    states = sorted({s for st, _ in CITIES.values() for s in st})
    with table.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["state", "wave", "log_general", "log_food", "cities"])
        for s in states:
            mine = [c for c, (st, _) in CITIES.items() if s in st and c not in short]
            if not mine:
                raise RuntimeError(f"state {s} has no city with a complete series")
            for y in WAVES:
                sel = [r for r in rows if r["city"] in mine and r["month"] in {f"{m} {y}" for m in MONTHS}]
                if len(sel) != len(mine) * len(MONTHS):
                    raise RuntimeError(f"state {s}, wave {y}: {len(sel)} city-months, not {len(mine) * len(MONTHS)}")
                w.writerow([s, y, repr(float(np.mean([np.log(float(r["general"])) for r in sel]))), repr(float(np.mean([np.log(float(r["food"])) for r in sel]))), len(mine)])
    print(f"wrote {table}: {len(states)} states, {len(WAVES)} waves")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--only", choices=["waves", "prices"])
    parser.add_argument("--structure", action="store_true")
    args = parser.parse_args()
    DATA.mkdir(exist_ok=True)
    if args.structure:
        structure()
        return
    if args.only in (None, "waves"):
        fetch_waves()
    if args.only in (None, "prices"):
        fetch_prices()


if __name__ == "__main__":
    main()
