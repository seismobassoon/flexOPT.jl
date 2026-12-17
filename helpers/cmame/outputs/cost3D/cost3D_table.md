| code | resolution | CFL | DOF | steps | threads/procs | prep. [s] | march [s] | total [s] | max RSS [GB] | err deep | err shallow |
|---|---|---|---|---|---|---|---|---|---|---|---|
| SPECFEM3D (NGLL 5) | element 2.0 km | – | 257499.0 | 2400.0 | 1 | 7.7 | 77.3 | 84.9 | – | 0.15 % | 0.05 % |
| SPECFEM3D (NGLL 5) | element 1.0 km | – | 1.927989e6 | 4800.0 | 1 | 42.4 | 799.1 | 841.5 | – | 0.00 % | 0.00 % |
| SPECFEM3D (NGLL 5) | element 0.5 km | – | 1.5453e7 | 9600.0 | 8 | 74.1 | 2406.9 | 2481.1 | – | 0.00 % | 0.00 % |
| flexOPT OPT3 cut-cell | Δx = 500 m | 0.30 | 353934 | 240 | 8 | 78.1 | 4.9 | 168.4 | 24.19 | 3.72 % | 2.95 % |
| flexOPT OPT3 cut-cell | Δx = 500 m | 0.50 | 353934 | 144 | 8 | 78.4 | 3.2 | 315.1 | 21.44 | 3.76 % | 3.12 % |
| flexOPT OPT3 cut-cell | Δx = 375 m | 0.50 | 607257 | 192 | 8 | 193.6 | 6.6 | 290.2 | 31.04 | 2.20 % | 2.10 % |
| flexOPT OPT5 cut-cell | Δx = 500 m | 0.30 | 353934 | 240 | 8 | 204.9 | 25.2 | 562.8 | 48.37 | 0.49 % | 0.25 % |
