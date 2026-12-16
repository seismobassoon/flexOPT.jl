| case | code | march | CFL | resolution | DOF | steps | threads | prep. [s] | march [s] | total [s] | max RSS [GB] | err deep | err shallow |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| hill | SPECFEM2D (NGLL 5) | explicit | – | element 2.0 km | 77602.0 | 1528.0 | 1 | 1.2 | 3.8 | 5.0 | – | 0.57 % | 1.54 % |
| hill | SPECFEM2D (NGLL 5) | explicit | – | element 1.0 km | NaN | NaN | 1 | – | – | 24.0 | – | 0.08 % | 0.28 % |
| hill | SPECFEM2D (NGLL 5) | explicit | – | element 0.5 km | NaN | NaN | 1 | – | – | 154.0 | – | 0.00 % | 0.00 % |
| hill | flexOPT OPT3 cut-cell | lu | 0.071 | Δx = 500 m | 81940 | 1528 | 8 | 113.3 | 29.3 | 143.2 | 5.14 | 21.41 % | 7.83 % |
| hill | flexOPT OPT3 cut-cell | lumped1 | 0.300 | Δx = 500 m | 81940 | 360 | 8 | 116.3 | 4.8 | 122.0 | 3.91 | 12.33 % | 10.13 % |
| hill | flexOPT OPT3 cut-cell | lumped1 | 0.600 | Δx = 500 m | 81940 | 180 | 8 | 99.9 | 1.4 | 102.0 | 3.92 | 9.95 % | 8.21 % |
| hill | flexOPT OPT3 cut-cell | lumped2 | 0.300 | Δx = 500 m | 81940 | 360 | 8 | 72.6 | 5.2 | 78.6 | 4.16 | 20.14 % | 7.30 % |
| hill | flexOPT OPT3 cut-cell | lumped2 | 0.600 | Δx = 500 m | 81940 | 180 | 8 | 59.3 | 1.5 | 61.5 | 4.27 | 20.39 % | 7.36 % |
| hill | flexOPT OPT3 cut-cell | lumped2 | 0.900 | Δx = 500 m | 81940 | 120 | 8 | 59.2 | 1.1 | 61.1 | 4.27 | 20.69 % | 7.69 % |
| hill | flexOPT OPT5 cut-cell | lu | 0.071 | Δx = 500 m | 81940 | 1528 | 8 | 253.2 | 80.6 | 334.4 | 8.10 | 2.37 % | 1.54 % |
| hill | flexOPT OPT5 cut-cell | lumped1 | 0.300 | Δx = 500 m | 81940 | 360 | 8 | 262.3 | 7.4 | 270.4 | 5.82 | 28.12 % | 11.91 % |
| hill | flexOPT OPT5 cut-cell | lumped2 | 0.300 | Δx = 500 m | 81940 | 360 | 8 | 85.3 | 8.5 | 94.4 | 6.49 | 0.67 % | 2.51 % |
| hill | flexOPT OPT5 cut-cell | lumped2 | 0.600 | Δx = 500 m | 81940 | 180 | 8 | 71.4 | 3.2 | 75.2 | 7.20 | 0.92 % | 2.70 % |
| tilt0 | SPECFEM2D (NGLL 5) | explicit | – | element 2.0 km | 77602.0 | 1528.0 | 1 | 0.2 | 3.8 | 4.0 | – | 0.22 % | 0.12 % |
| tilt0 | SPECFEM2D (NGLL 5) | explicit | – | element 1.0 km | NaN | NaN | 1 | – | – | 24.0 | – | 0.01 % | 0.01 % |
| tilt0 | SPECFEM2D (NGLL 5) | explicit | – | element 0.5 km | NaN | NaN | 1 | – | – | 154.0 | – | 0.00 % | 0.00 % |
| tilt0 | flexOPT OPT3 cut-cell | lu | 0.071 | Δx = 500 m | 79048 | 1528 | 1 | 110.9 | 27.7 | 139.3 | 5.47 | 22.32 % | 9.41 % |
| tilt0 | flexOPT OPT3 cut-cell | lu | 0.071 | Δx = 500 m | 79048 | 1528 | 8 | 112.8 | 26.8 | 140.3 | 4.82 | 22.32 % | 9.41 % |
| tilt0 | flexOPT OPT3 cut-cell | lu | 0.071 | Δx = 375 m | 140392 | 2037 | 8 | 142.8 | 64.2 | 207.6 | 7.33 | 13.65 % | 5.07 % |
| tilt0 | flexOPT OPT3 cut-cell | lu | 0.071 | Δx = 250 m | 311688 | 3055 | 8 | 233.9 | 230.8 | 465.4 | 16.42 | 6.25 % | 2.12 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped1 | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 117.1 | 5.1 | 122.9 | 3.80 | 12.62 % | 10.95 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped1 | 0.600 | Δx = 500 m | 79048 | 180 | 8 | 100.5 | 1.3 | 102.5 | 3.81 | 10.18 % | 8.80 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped1 | 0.900 | Δx = 500 m | 79048 | 120 | 8 | 99.7 | 1.0 | 101.4 | 3.81 | 7.30 % | 5.70 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2 | 0.071 | Δx = 500 m | 79048 | 1528 | 8 | 80.1 | 14.9 | 95.7 | 5.21 | 20.81 % | 8.81 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2 | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 65.1 | 2.9 | 68.8 | 5.39 | 21.00 % | 8.57 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2 | 0.600 | Δx = 500 m | 79048 | 180 | 8 | 64.7 | 1.6 | 67.0 | 5.39 | 21.26 % | 8.65 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2 | 0.900 | Δx = 500 m | 79048 | 120 | 8 | 64.6 | 1.0 | 66.4 | 5.39 | 21.56 % | 9.07 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2 | 0.900 | Δx = 375 m | 140392 | 160 | 8 | 76.2 | 4.9 | 81.8 | 5.21 | 13.66 % | 4.62 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2 | 0.900 | Δx = 250 m | 311688 | 240 | 8 | 76.9 | 10.2 | 87.8 | 8.53 | 6.25 % | 2.09 % |
| tilt0 | flexOPT OPT5 cut-cell | lu | 0.071 | Δx = 500 m | 79048 | 1528 | 8 | 266.7 | 80.6 | 348.0 | 7.79 | 2.48 % | 0.70 % |
| tilt0 | flexOPT OPT5 cut-cell | lu | 0.150 | Δx = 500 m | 79048 | 720 | 8 | 248.5 | 39.9 | 289.1 | 7.35 | 2.50 % | 0.70 % |
| tilt0 | flexOPT OPT5 cut-cell | lu | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 225.8 | 19.4 | 245.8 | 7.35 | 2.50 % | 0.70 % |
| tilt0 | flexOPT OPT5 cut-cell | lu | 0.600 | Δx = 500 m | 79048 | 180 | 8 | 243.3 | 12.6 | 256.5 | 7.06 | 2.51 % | 0.71 % |
| tilt0 | flexOPT OPT5 cut-cell | lu | 0.071 | Δx = 375 m | 140392 | 2037 | 8 | 376.0 | 210.4 | 587.1 | 12.95 | 1.72 % | 1.33 % |
| tilt0 | flexOPT OPT5 cut-cell | lu | 0.071 | Δx = 250 m | 311688 | 3055 | 8 | 731.0 | 1042.7 | 1774.4 | 24.48 | 0.38 % | 0.14 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped1 | 0.150 | Δx = 500 m | 79048 | 720 | 8 | 467.3 | 11.9 | 479.9 | 6.18 | 29.58 % | 13.96 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped1 | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 259.4 | 6.1 | 266.2 | 6.21 | 28.93 % | 13.43 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped1 | 0.600 | Δx = 500 m | 79048 | 180 | 8 | 228.7 | 2.6 | 232.0 | 6.27 | 26.24 % | 11.27 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.071 | Δx = 500 m | 79048 | 1528 | 8 | 84.1 | 26.5 | 111.3 | 7.43 | 0.64 % | 0.69 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.150 | Δx = 500 m | 79048 | 720 | 8 | 70.3 | 11.6 | 82.6 | 7.43 | 0.64 % | 0.68 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 70.9 | 6.2 | 77.7 | 7.43 | 0.68 % | 0.68 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.450 | Δx = 500 m | 79048 | 240 | 8 | 70.7 | 3.9 | 75.3 | 8.14 | 0.78 % | 0.68 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.600 | Δx = 500 m | 79048 | 180 | 8 | 70.5 | 3.2 | 74.4 | 8.98 | 0.92 % | 0.69 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.750 | Δx = 500 m | 79048 | 144 | 8 | 72.1 | 2.5 | 75.4 | 8.98 | 1.15 % | 0.71 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.900 | Δx = 500 m | 79048 | 120 | 8 | 72.0 | 2.2 | 74.8 | 8.98 | 1.41 % | 0.81 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.900 | Δx = 375 m | 140392 | 160 | 8 | 85.7 | 7.3 | 93.7 | 9.78 | 1.47 % | 1.16 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.450 | Δx = 250 m | 311688 | 480 | 8 | 97.5 | 33.1 | 131.3 | 18.52 | 0.34 % | 0.21 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.600 | Δx = 250 m | 311688 | 360 | 8 | 84.0 | 23.2 | 107.9 | 18.80 | 0.34 % | 0.21 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.900 | Δx = 250 m | 311688 | 240 | 8 | 84.2 | 15.7 | 100.6 | 18.80 | 0.36 % | 1536285.64 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped4 | 0.150 | Δx = 500 m | 79048 | 720 | 8 | 254.6 | 18.0 | 273.3 | 6.57 | 2.48 % | 0.71 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped4 | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 226.5 | 7.9 | 235.1 | 6.57 | 2.48 % | 0.71 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped4 | 0.600 | Δx = 500 m | 79048 | 180 | 8 | 241.9 | 6.4 | 249.0 | 5.46 | 2.50 % | 0.70 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped4 | 0.600 | Δx = 250 m | 311688 | 360 | 8 | 737.1 | 33.2 | 771.0 | 15.63 | 0.38 % | 0.15 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped8 | 0.150 | Δx = 500 m | 79048 | 720 | 8 | 243.8 | 26.2 | 270.7 | 6.30 | 2.50 % | 0.70 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped8 | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 221.7 | 12.1 | 234.5 | 6.30 | 2.50 % | 0.70 % |
