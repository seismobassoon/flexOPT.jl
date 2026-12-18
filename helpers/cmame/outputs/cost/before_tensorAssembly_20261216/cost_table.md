| case | code | march | CFL | resolution | DOF | steps | threads | prep. [s] | march [s] | total [s] | max RSS [GB] | err deep | err shallow |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| hill | SPECFEM2D (NGLL 5) | explicit | – | element 2.0 km | 77602.0 | 1528.0 | 1 | 1.2 | 3.8 | 5.0 | – | 0.57 % | 1.54 % |
| hill | SPECFEM2D (NGLL 5) | explicit | – | element 1.0 km | NaN | NaN | 1 | – | – | 24.0 | – | 0.08 % | 0.28 % |
| hill | SPECFEM2D (NGLL 5) | explicit | – | element 0.5 km | NaN | NaN | 1 | – | – | 154.0 | – | 0.00 % | 0.00 % |
| hill | flexOPT OPT3 cut-cell | lu | 0.071 | Δx = 500 m | 81940 | 1528 | 8 | 113.3 | 29.3 | 143.2 | 5.14 | 21.41 % | 7.83 % |
| hill | flexOPT OPT3 cut-cell | lumped1 | 0.300 | Δx = 500 m | 81940 | 360 | 8 | 116.3 | 4.8 | 122.0 | 3.91 | 12.33 % | 10.13 % |
| hill | flexOPT OPT3 cut-cell | lumped1 | 0.600 | Δx = 500 m | 81940 | 180 | 8 | 99.9 | 1.4 | 102.0 | 3.92 | 9.95 % | 8.21 % |
| hill | flexOPT OPT3 cut-cell | lumped2 | 0.300 | Δx = 500 m | 81940 | 360 | 8 | 144.2 | 5.3 | 150.2 | 4.06 | 20.14 % | 7.30 % |
| hill | flexOPT OPT3 cut-cell | lumped2 | 0.600 | Δx = 500 m | 81940 | 180 | 8 | 128.9 | 1.5 | 131.1 | 4.14 | 20.39 % | 7.36 % |
| hill | flexOPT OPT3 cut-cell | lumped2 | 0.900 | Δx = 500 m | 81940 | 120 | 8 | 129.2 | 1.1 | 131.1 | 5.34 | 20.69 % | 7.69 % |
| hill | flexOPT OPT5 cut-cell | lu | 0.071 | Δx = 500 m | 81940 | 1528 | 8 | 253.2 | 80.6 | 334.4 | 8.10 | 2.37 % | 1.54 % |
| hill | flexOPT OPT5 cut-cell | lumped1 | 0.300 | Δx = 500 m | 81940 | 360 | 8 | 262.3 | 7.4 | 270.4 | 5.82 | 28.12 % | 11.91 % |
| hill | flexOPT OPT5 cut-cell | lumped2 | 0.300 | Δx = 500 m | 81940 | 360 | 8 | 294.1 | 8.4 | 303.2 | 5.88 | 0.67 % | 2.51 % |
| hill | flexOPT OPT5 cut-cell | lumped2 | 0.600 | Δx = 500 m | 81940 | 180 | 8 | 272.2 | 3.1 | 276.0 | 6.02 | 0.92 % | 2.70 % |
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
| tilt0 | flexOPT OPT3 cut-cell | lumped2 | 0.071 | Δx = 500 m | 79048 | 1528 | 8 | 110.7 | 14.4 | 125.9 | 4.55 | 20.77 % | 8.80 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2 | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 95.7 | 3.0 | 99.4 | 4.55 | 21.00 % | 8.57 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2 | 0.600 | Δx = 500 m | 79048 | 180 | 8 | 95.7 | 1.5 | 97.9 | 4.55 | 21.26 % | 8.65 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2 | 0.900 | Δx = 500 m | 79048 | 120 | 8 | 95.9 | 1.0 | 97.6 | 4.78 | 21.56 % | 9.07 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2 | 0.900 | Δx = 375 m | 140392 | 160 | 8 | 140.6 | 4.8 | 146.1 | 4.83 | 13.66 % | 4.62 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2 | 0.900 | Δx = 250 m | 311688 | 240 | 8 | 232.0 | 10.0 | 242.7 | 7.44 | 6.26 % | 2.09 % |
| tilt0 | flexOPT OPT5 cut-cell | lu | 0.071 | Δx = 500 m | 79048 | 1528 | 8 | 266.7 | 80.6 | 348.0 | 7.79 | 2.48 % | 0.70 % |
| tilt0 | flexOPT OPT5 cut-cell | lu | 0.150 | Δx = 500 m | 79048 | 720 | 8 | 248.5 | 39.9 | 289.1 | 7.35 | 2.50 % | 0.70 % |
| tilt0 | flexOPT OPT5 cut-cell | lu | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 225.8 | 19.4 | 245.8 | 7.35 | 2.50 % | 0.70 % |
| tilt0 | flexOPT OPT5 cut-cell | lu | 0.600 | Δx = 500 m | 79048 | 180 | 8 | 243.3 | 12.6 | 256.5 | 7.06 | 2.51 % | 0.71 % |
| tilt0 | flexOPT OPT5 cut-cell | lu | 0.071 | Δx = 375 m | 140392 | 2037 | 8 | 376.0 | 210.4 | 587.1 | 12.95 | 1.72 % | 1.33 % |
| tilt0 | flexOPT OPT5 cut-cell | lu | 0.071 | Δx = 250 m | 311688 | 3055 | 8 | 731.0 | 1042.7 | 1774.4 | 24.48 | 0.38 % | 0.14 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped1 | 0.150 | Δx = 500 m | 79048 | 720 | 8 | 467.3 | 11.9 | 479.9 | 6.18 | 29.58 % | 13.96 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped1 | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 259.4 | 6.1 | 266.2 | 6.21 | 28.93 % | 13.43 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped1 | 0.600 | Δx = 500 m | 79048 | 180 | 8 | 228.7 | 2.6 | 232.0 | 6.27 | 26.24 % | 11.27 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.071 | Δx = 500 m | 79048 | 1528 | 8 | 253.6 | 26.8 | 281.1 | 6.84 | 0.62 % | 0.68 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.150 | Δx = 500 m | 79048 | 720 | 8 | 224.4 | 11.4 | 236.5 | 6.84 | 0.64 % | 0.68 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 225.8 | 5.8 | 232.3 | 6.84 | 0.68 % | 0.68 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.450 | Δx = 500 m | 79048 | 240 | 8 | 226.2 | 4.0 | 230.9 | 8.89 | 0.78 % | 0.68 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.600 | Δx = 500 m | 79048 | 180 | 8 | 226.4 | 3.0 | 230.1 | 8.97 | 0.93 % | 0.69 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.750 | Δx = 500 m | 79048 | 144 | 8 | 226.9 | 2.4 | 230.0 | 8.97 | 1.15 % | 0.71 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.900 | Δx = 500 m | 79048 | 120 | 8 | 226.5 | 2.0 | 229.2 | 8.97 | 1.42 % | 0.81 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.900 | Δx = 375 m | 140392 | 160 | 8 | 372.7 | 7.2 | 380.5 | 8.56 | 1.48 % | 1.17 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.450 | Δx = 250 m | 311688 | 480 | 8 | 708.8 | 30.6 | 740.0 | 16.85 | 0.32 % | 0.19 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.600 | Δx = 250 m | 311688 | 360 | 8 | 718.6 | 25.6 | 744.9 | 16.21 | 0.33 % | 0.19 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.900 | Δx = 250 m | 311688 | 240 | 8 | 735.5 | 18.1 | 754.2 | 15.81 | 0.35 % | 1536174.14 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped4 | 0.150 | Δx = 500 m | 79048 | 720 | 8 | 254.6 | 18.0 | 273.3 | 6.57 | 2.48 % | 0.71 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped4 | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 226.5 | 7.9 | 235.1 | 6.57 | 2.48 % | 0.71 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped4 | 0.600 | Δx = 500 m | 79048 | 180 | 8 | 241.9 | 6.4 | 249.0 | 5.46 | 2.50 % | 0.70 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped4 | 0.600 | Δx = 250 m | 311688 | 360 | 8 | 737.1 | 33.2 | 771.0 | 15.63 | 0.38 % | 0.15 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped8 | 0.150 | Δx = 500 m | 79048 | 720 | 8 | 243.8 | 26.2 | 270.7 | 6.30 | 2.50 % | 0.70 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped8 | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 221.7 | 12.1 | 234.5 | 6.30 | 2.50 % | 0.70 % |
