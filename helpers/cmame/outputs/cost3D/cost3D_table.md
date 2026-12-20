| code | resolution | CFL | DOF | steps | threads/procs | prep. [s] | march [s] | total [s] | max RSS [GB] | err deep | err shallow |
|---|---|---|---|---|---|---|---|---|---|---|---|
| SPECFEM3D (NGLL 5) | element 2.0 km | – | 257499.0 | 2400.0 | 1 | 7.7 | 77.3 | 84.9 | – | 0.15 % | 0.05 % |
| SPECFEM3D (NGLL 5) | element 1.0 km | – | 1.927989e6 | 4800.0 | 1 | 42.4 | 799.1 | 841.5 | – | 0.00 % | 0.00 % |
| SPECFEM3D (NGLL 5) | element 0.5 km | – | 1.5453e7 | 9600.0 | 8 | 74.1 | 2406.9 | 2481.1 | – | 0.00 % | 0.00 % |
| flexOPT OPT3 cut-cell | Δx = 500 m | 0.30 | 353934 | 240 | 8 | 60.9 | 12.6 | 170.8 | 20.76 | 3.72 % | 2.95 % |
| flexOPT OPT3 cut-cell | Δx = 500 m | 0.50 | 353934 | 144 | 8 | 38.9 | 3.9 | 116.5 | 20.86 | 3.76 % | 3.12 % |
| flexOPT OPT3 cut-cell | Δx = 375 m | 0.50 | 607257 | 192 | 8 | 151.1 | 20.9 | 284.1 | 29.03 | 2.20 % | 2.10 % |
| flexOPT OPT3 cut-cell [matrix-free/metal] | Δx = 500 m | 0.50 | 353934 | 144 | 8 | 13.7 | 1.6 | 134.5 | 4.19 | 3.76 % | 3.12 % |
| flexOPT OPT3 cut-cell [matrix-free/metal] | Δx = 375 m | 0.50 | 607257 | 192 | 8 | 18.0 | 2.2 | 138.7 | 5.76 | 2.17 % | 1.80 % |
| flexOPT OPT3 cut-cell [matrix-free/metal] | Δx = 250 m | 0.50 | 1517250 | 288 | 8 | 19.0 | 3.9 | 148.2 | 5.42 | 0.98 % | 0.76 % |
| flexOPT OPT3 cut-cell [matrix-free/metal] ghosts | Δx = 500 m | 0.30 | 353934 | 240 | 8 | 19.2 | 2.0 | 133.3 | 5.05 | 3.73 % | 3.11 % |
| flexOPT OPT3 cut-cell [matrix-free/metal] ghosts | Δx = 375 m | 0.30 | 607257 | 320 | 8 | 24.6 | 4.3 | 141.4 | 5.82 | 2.18 % | 1.86 % |
| flexOPT OPT3 cut-cell [matrix-free/metal] ghosts | Δx = 250 m | 0.30 | 1517250 | 480 | 8 | 28.4 | 6.4 | 145.6 | 6.72 | 0.99 % | 0.79 % |
| flexOPT OPT5 cut-cell | Δx = 500 m | 0.30 | 353934 | 240 | 8 | 204.9 | 25.2 | 562.8 | 48.37 | 0.49 % | 0.25 % |
| flexOPT OPT5 cut-cell [matrix-free/metal] | Δx = 500 m | 0.30 | 353934 | 240 | 8 | 96.5 | 4.2 | 494.9 | 14.39 | 0.49 % | 0.25 % |
| flexOPT OPT5 cut-cell [matrix-free/metal] | Δx = 375 m | 0.30 | 607257 | 320 | 8 | 108.0 | 8.0 | 487.4 | 19.64 | 0.37 % | 0.25 % |
| flexOPT OPT5 cut-cell [matrix-free/metal] ghosts | Δx = 500 m | 0.30 | 353934 | 240 | 8 | 100.0 | 5.5 | 459.6 | 13.47 | 0.48 % | 0.22 % |
| flexOPT OPT5 cut-cell [matrix-free/metal] ghosts | Δx = 375 m | 0.30 | 607257 | 320 | 8 | 134.5 | 14.1 | 507.0 | 14.15 | 0.37 % | 0.27 % |
