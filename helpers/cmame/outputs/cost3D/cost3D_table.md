| code | resolution | CFL | DOF | steps | threads/procs | prep. [s] | march [s] | total [s] | max RSS [GB] | err deep | err shallow |
|---|---|---|---|---|---|---|---|---|---|---|---|
| SPECFEM3D (NGLL 5) | element 2.0 km | – | 257499.0 | 2400.0 | 1 | 7.7 | 77.3 | 84.9 | – | 0.15 % | 0.05 % |
| SPECFEM3D (NGLL 5) | element 1.0 km | – | 1.927989e6 | 4800.0 | 1 | 42.4 | 799.1 | 841.5 | – | 0.00 % | 0.00 % |
| SPECFEM3D (NGLL 5) | element 0.5 km | – | 1.5453e7 | 9600.0 | 8 | 74.1 | 2406.9 | 2481.1 | – | 0.00 % | 0.00 % |
| flexOPT OPT3 cut-cell | Δx = 500 m | 0.30 | 353934 | 240 | 8 | 60.9 | 12.6 | 170.8 | 20.76 | 3.72 % | 2.95 % |
| flexOPT OPT3 cut-cell | Δx = 500 m | 0.50 | 353934 | 144 | 8 | 38.9 | 3.9 | 116.5 | 20.86 | 3.76 % | 3.12 % |
| flexOPT OPT3 cut-cell | Δx = 375 m | 0.50 | 607257 | 192 | 8 | 151.1 | 20.9 | 284.1 | 29.03 | 2.20 % | 2.10 % |
| flexOPT OPT3 cut-cell [matrix-free/metal] | Δx = 500 m | 0.50 | 353934 | 144 | 8 | 39.9 | 1.7 | 155.8 | 4.39 | 3.76 % | 3.12 % |
| flexOPT OPT3 cut-cell [matrix-free/metal] | Δx = 375 m | 0.50 | 607257 | 192 | 8 | 36.3 | 2.3 | 149.9 | 5.75 | 2.17 % | 1.80 % |
| flexOPT OPT3 cut-cell [matrix-free/metal] | Δx = 250 m | 0.50 | 1517250 | 288 | 8 | 35.1 | 3.1 | 142.6 | 5.45 | 0.98 % | 0.76 % |
| flexOPT OPT5 cut-cell | Δx = 500 m | 0.30 | 353934 | 240 | 8 | 204.9 | 25.2 | 562.8 | 48.37 | 0.49 % | 0.25 % |
| flexOPT OPT5 cut-cell [matrix-free/metal] | Δx = 500 m | 0.30 | 353934 | 240 | 8 | 101.7 | 4.7 | 476.8 | 14.21 | 0.49 % | 0.25 % |
| flexOPT OPT5 cut-cell [matrix-free/metal] | Δx = 375 m | 0.30 | 607257 | 320 | 8 | 171.0 | 10.0 | 548.6 | 19.54 | 0.37 % | 0.25 % |
