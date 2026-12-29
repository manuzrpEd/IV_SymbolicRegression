# Phase 44: the new truths

Written by `experiments/phase44.py --part calib` from the whole survey (no replication of the design).
The additive truth of Phase 42 has sd 0.111. Distances are root mean squares over the 32,007 households divided by the sd of the truth; the distance to the lists is that of the nearest candidate (library or template) fitted by the procedure's first two steps on 4,000 households with noise of 0.05 sd.

| truth | sd | to the additive form | to the cubic in the two logs | to the lists | to the templates | nearest listed form |
|---|---:|---:|---:|---:|---:|---|
| srx_public_transport | 0.133 | 0.172 | 0.064 | 0.057 | 0.178 | `9.88553442891039/(x0 + 3.02276363356629)**2.25302253638887 + 2.34800679462482/(x1 + 1.2108` |
| srx_clothing | 0.080 | 0.487 | 0.264 | 0.318 | 0.349 | `(0.911899622363489/(x1 + 0.408640171750684)**0.0432152775790045 + 0.107477057513848*exp(-1` |
| bump25 | 0.115 | 0.243 | 0.155 | 0.149 | 0.216 | `(0.701289251157123/(x1 + 1.99196474991207)**0.367091891082512 + 0.50075910312042*exp(-0.75` |
| bump50 | 0.124 | 0.447 | 0.286 | 0.320 | 0.400 | `(1.83859027392408/(x1 + 6.19232870040768)**0.660068106647308 + 0.511495765703009*exp(-0.86` |
| inter35 | 0.118 | 0.330 | 0.000 | 0.002 | 0.002 | `0.158779380117662*log(x0)*log(x1) - 0.374809197016889*log(x0) - 0.0993535494233149*log(x1)` |
| kink35 | 0.118 | 0.330 | 0.132 | 0.100 | 0.139 | `0.243775368871271/(x0 + 0.291210154177029)**1.2712058495809 + 0.860928482908568/(x1 + 0.47` |
| logis35 | 0.118 | 0.330 | 0.194 | 0.171 | 0.343 | `(0.313002764798642*exp(-0.280764847136008*x1) + 0.64323568416075*exp(-1.12335679588669*x0)` |
| sizex35 | 0.118 | 0.330 | 0.007 | 0.058 | 0.058 | `0.00132295302400084*log(x0)**2 + 0.161655481115196*log(x0)*log(x1) - 0.379604038184308*log` |

- `srx_public_transport`: found on public_transport as `0.100650312420973*exp(x0/x1 - Max(0.75459259279394, x0))`; on food at home `0.696540878687945*exp(x0/x1 - Max(0.0831266379761583, x0))`
- `srx_clothing`: found on clothing as `(0.0475572974144595*x1 - 0.0490946386089752*((1.5098373817169/x1)**x0)**x0)/x1`; on food at home `(0.2786455290668*x1 + 1.01568876862169*((0.518914242918827/x1)**x0)**x0)/x1`
