# Production data used by `experiments/phase43_scope.py` (scoping only)

The folder `data/` is not under version control. To restore these files, download the two source packages from CRAN and
extract only the data and documentation files named below (nothing of the packages is installed or run):

| Folder | Source | SHA-256 of the archive | Files extracted |
|---|---|---|---|
| `prodest/` | https://cran.r-project.org/src/contrib/prodest_1.0.2.tar.gz | `baa28cad858a869e481fb4f7c43ed3902a944143d1c236282386f54e7974527b` | `prodest/data/chilean.rda`, `prodest/man/chilean.Rd`, `prodest/DESCRIPTION` |
| `gnrprod/` | https://cran.r-project.org/src/contrib/gnrprod_1.1.2.tar.gz | `e7724d403d9163ea8472ca025f5d4aa0ba7cf35a4e681d85bde859f02f6660ae` | `gnrprod/data/colombian.rda`, `gnrprod/man/colombian.Rd`, `gnrprod/DESCRIPTION` |

    mkdir -p data/production/prodest data/production/gnrprod
    curl -L -o data/production/prodest/prodest_1.0.2.tar.gz https://cran.r-project.org/src/contrib/prodest_1.0.2.tar.gz
    tar xzf data/production/prodest/prodest_1.0.2.tar.gz -C data/production/prodest prodest/data/chilean.rda prodest/man/chilean.Rd prodest/DESCRIPTION
    curl -L -o data/production/gnrprod/gnrprod_1.1.2.tar.gz https://cran.r-project.org/src/contrib/gnrprod_1.1.2.tar.gz
    tar xzf data/production/gnrprod/gnrprod_1.1.2.tar.gz -C data/production/gnrprod gnrprod/data/colombian.rda gnrprod/man/colombian.Rd gnrprod/DESCRIPTION

Downloaded on 26 December 2026. Both packages state the licence GPL-3 in their DESCRIPTION files.

- `chilean` (prodest 1.0.2): "Sectoral subsample of Chilean firm-level production data covering 1996-2006"; 2,544
  observations, 497 firms; log value added, log capital, log skilled and unskilled labour, log materials, log
  investment, firm, year. Source named by the package: Instituto Nacional de Estadisticas de Chile, ENIA. The package
  does not say which sector, how the subsample was drawn, or whether values were altered.
- `colombian` (gnrprod 1.1.2): "Plant-level production data for the food products industry (ISIC 311) in Colombia";
  6,187 observations, 912 plants, 1981-1991; log real gross output, log labour, log real capital, log real intermediate
  inputs, log intermediate share, plant, year. Reference named by the package: Gandhi, Navarro and Rivers (2020).

The files are read as data only (`pyreadr`), never executed.
