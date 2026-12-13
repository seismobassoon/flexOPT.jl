| case | code | resolution | DOF | steps | threads | prep. [s] | march [s] | total [s] | max RSS [GB] | err deep | err shallow |
|---|---|---|---|---|---|---|---|---|---|---|---|
| hill | SPECFEM2D (NGLL 5) | element 2.0 km | 77602.0 | 1528.0 | 1 | 1.2 | 3.8 | 5.0 | – | 0.57 % | 1.54 % |
| hill | SPECFEM2D (NGLL 5) | element 1.0 km | 308802.0 | 3055.0 | 1 | 1.8 | 22.2 | 24.0 | – | 0.08 % | 0.28 % |
| hill | SPECFEM2D (NGLL 5) | element 0.5 km | 1.232002e6 | 6110.0 | 1 | 7.5 | 146.5 | 154.0 | – | 0.00 % | 0.00 % |
| hill | flexOPT OPT3 cut-cell | Δx = 500 m | 81940 | 1528 | 8 | 113.3 | 29.3 | 143.2 | 5.14 | 21.41 % | 7.83 % |
| hill | flexOPT OPT5 cut-cell | Δx = 500 m | 81940 | 1528 | 8 | 253.2 | 80.6 | 334.4 | 8.10 | 2.37 % | 1.54 % |
| tilt0 | SPECFEM2D (NGLL 5) | element 2.0 km | 77602.0 | 1528.0 | 1 | 0.2 | 3.8 | 4.0 | – | 0.22 % | 0.12 % |
| tilt0 | SPECFEM2D (NGLL 5) | element 1.0 km | 308802.0 | 3055.0 | 1 | 1.7 | 22.3 | 24.0 | – | 0.01 % | 0.01 % |
| tilt0 | SPECFEM2D (NGLL 5) | element 0.5 km | 1.232002e6 | 6110.0 | 1 | 7.3 | 146.7 | 154.0 | – | 0.00 % | 0.00 % |
| tilt0 | flexOPT OPT3 cut-cell | Δx = 500 m | 79048 | 1528 | 1 | 110.9 | 27.7 | 139.3 | 5.47 | 22.32 % | 9.41 % |
| tilt0 | flexOPT OPT3 cut-cell | Δx = 500 m | 79048 | 1528 | 8 | 112.8 | 26.8 | 140.3 | 4.82 | 22.32 % | 9.41 % |
| tilt0 | flexOPT OPT3 cut-cell | Δx = 375 m | 140392 | 2037 | 8 | 142.8 | 64.2 | 207.6 | 7.33 | 13.65 % | 5.07 % |
| tilt0 | flexOPT OPT3 cut-cell | Δx = 250 m | 311688 | 3055 | 8 | 233.9 | 230.8 | 465.4 | 16.42 | 6.25 % | 2.12 % |
| tilt0 | flexOPT OPT5 cut-cell | Δx = 500 m | 79048 | 1528 | 8 | 266.7 | 80.6 | 348.0 | 7.79 | 2.48 % | 0.70 % |
| tilt0 | flexOPT OPT5 cut-cell | Δx = 375 m | 140392 | 2037 | 8 | 376.0 | 210.4 | 587.1 | 12.95 | 1.72 % | 1.33 % |
| tilt0 | flexOPT OPT5 cut-cell | Δx = 250 m | 311688 | 3055 | 8 | 731.0 | 1042.7 | 1774.4 | 24.48 | 0.38 % | 0.14 % |
