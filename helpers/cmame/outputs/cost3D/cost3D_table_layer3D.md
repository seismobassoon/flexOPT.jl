| code | resolution | CFL | DOF | steps | threads/procs | prep. [s] | march [s] | total [s] | max RSS [GB] | err deep | err shallow |
|---|---|---|---|---|---|---|---|---|---|---|---|
| SPECFEM3D (NGLL 5) | element 2.0 km | – | 257499.0 | 2400.0 | 1 | 7.7 | 80.5 | 88.2 | – | 0.27 % | 0.11 % |
| SPECFEM3D (NGLL 5) | element 1.0 km | – | 1.927989e6 | 4800.0 | 1 | 75.6 | 974.9 | 1050.5 | – | 0.00 % | 0.00 % |
| SPECFEM3D (NGLL 5) | element 0.5 km | – | 1.5453e7 | 9600.0 | 8 | 202.1 | 5534.8 | 5737.0 | – | 0.00 % | 0.00 % |
| flexOPT OPT3 cut-cell | Δx = 500 m | 0.50 | 353934 | 144 | 8 | 94.0 | 13.3 | 338.9 | 21.33 | 6.11 % | 4.80 % |
| flexOPT OPT3 cut-cell | Δx = 375 m | 0.50 | 607257 | 192 | 8 | 217.7 | 24.2 | 495.3 | 33.44 | 3.81 % | 3.30 % |
| flexOPT OPT3 cut-cell (harmonic) | Δx = 500 m | 0.50 | 353934 | 144 | 8 | 115.1 | 15.8 | 402.0 | 19.70 | 4.48 % | 3.74 % |
| flexOPT OPT3 cut-cell (harmonic) | Δx = 375 m | 0.50 | 607257 | 192 | 8 | 271.9 | 24.9 | 648.2 | 31.05 | 3.09 % | 2.81 % |
| flexOPT OPT3 cut-cell (harmonic) [matrix-free/metal] | Δx = 500 m | 0.50 | 353934 | 144 | 8 | 17.4 | 1.9 | 150.7 | 4.47 | 4.48 % | 3.74 % |
| flexOPT OPT3 cut-cell (harmonic) [matrix-free/metal] | Δx = 375 m | 0.50 | 607257 | 192 | 8 | 20.1 | 2.6 | 165.9 | 5.94 | 2.93 % | 2.27 % |
| flexOPT OPT3 cut-cell (harmonic) [matrix-free/metal] ghosts | Δx = 500 m | 0.30 | 353934 | 240 | 8 | 18.8 | 1.9 | 132.8 | 5.35 | 4.45 % | 3.48 % |
| flexOPT OPT3 cut-cell (harmonic) [matrix-free/metal] ghosts | Δx = 375 m | 0.30 | 607257 | 320 | 8 | 23.4 | 4.3 | 138.8 | 5.73 | 2.97 % | 2.08 % |
| flexOPT OPT3 cut-cell (point material) | Δx = 500 m | 0.50 | 353934 | 144 | 8 | 95.0 | 11.3 | 273.8 | 20.90 | 11.26 % | 8.37 % |
| flexOPT OPT3 cut-cell (point material) | Δx = 375 m | 0.50 | 607257 | 192 | 8 | 94.6 | 22.9 | 249.9 | 30.90 | 2.17 % | 2.13 % |
| flexOPT OPT5 cut-cell | Δx = 500 m | 0.30 | 353934 | 240 | 8 | 487.6 | 93.9 | 1712.1 | 31.73 | 2.37 % | 1.73 % |
| flexOPT OPT5 cut-cell (harmonic) | Δx = 500 m | 0.30 | 353934 | 240 | 8 | 545.2 | 86.4 | 1722.8 | 32.48 | 0.84 % | 0.50 % |
| flexOPT OPT5 cut-cell (harmonic) [matrix-free/metal] | Δx = 500 m | 0.30 | 353934 | 240 | 8 | 83.6 | 3.7 | 455.6 | 13.51 | 0.84 % | 0.50 % |
| flexOPT OPT5 cut-cell (harmonic) [matrix-free/metal] | Δx = 375 m | 0.30 | 607257 | 320 | 8 | 110.3 | 8.2 | 486.0 | 19.26 | 0.59 % | 0.41 % |
| flexOPT OPT5 cut-cell (harmonic) [matrix-free/metal] ghosts | Δx = 500 m | 0.30 | 353934 | 240 | 8 | 101.8 | 5.7 | 457.4 | 12.64 | 0.84 % | 0.49 % |
| flexOPT OPT5 cut-cell (harmonic) [matrix-free/metal] ghosts | Δx = 375 m | 0.30 | 607257 | 320 | 8 | 136.7 | 13.4 | 478.4 | 15.15 | 0.59 % | 0.38 % |
| flexOPT OPT5 cut-cell (point material) | Δx = 500 m | 0.30 | 353934 | 240 | 8 | 625.4 | 79.0 | 1485.0 | 34.86 | 7.77 % | 5.52 % |
