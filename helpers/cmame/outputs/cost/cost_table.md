| case | code | march | CFL | resolution | DOF | steps | threads | prep. [s] | march [s] | total [s] | max RSS [GB] | err deep | err shallow |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| hill | SPECFEM2D (NGLL 5) | explicit | – | element 2.0 km | 77602.0 | 1528.0 | 1 | 1.2 | 3.8 | 5.0 | – | 0.57 % | 1.54 % |
| hill | SPECFEM2D (NGLL 5) | explicit | – | element 1.0 km | NaN | NaN | 1 | – | – | 24.0 | – | 0.08 % | 0.28 % |
| hill | SPECFEM2D (NGLL 5) | explicit | – | element 0.5 km | NaN | NaN | 1 | – | – | 154.0 | – | 0.00 % | 0.00 % |
| hill | flexOPT OPT3 cut-cell | lu | 0.071 | Δx = 500 m | 81940 | 1528 | 8 | 28.3 | 29.5 | 58.5 | 5.22 | 21.41 % | 7.83 % |
| hill | flexOPT OPT3 cut-cell | lumped1 | 0.300 | Δx = 500 m | 81940 | 360 | 8 | 26.9 | 5.0 | 32.6 | 3.78 | 12.33 % | 10.13 % |
| hill | flexOPT OPT3 cut-cell | lumped1 | 0.600 | Δx = 500 m | 81940 | 180 | 8 | 22.3 | 1.3 | 24.2 | 3.89 | 9.95 % | 8.21 % |
| hill | flexOPT OPT3 cut-cell | lumped2 | 0.300 | Δx = 500 m | 81940 | 360 | 8 | 25.8 | 5.3 | 31.8 | 3.90 | 20.14 % | 7.30 % |
| hill | flexOPT OPT3 cut-cell | lumped2 | 0.600 | Δx = 500 m | 81940 | 180 | 8 | 21.4 | 1.5 | 23.5 | 3.94 | 20.40 % | 7.36 % |
| hill | flexOPT OPT3 cut-cell | lumped2 | 0.900 | Δx = 500 m | 81940 | 120 | 8 | 21.3 | 1.0 | 23.0 | 4.33 | 20.69 % | 7.69 % |
| hill | flexOPT OPT5 cut-cell | lu | 0.071 | Δx = 500 m | 81940 | 1528 | 8 | 42.9 | 80.7 | 124.3 | 8.19 | 2.37 % | 1.54 % |
| hill | flexOPT OPT5 cut-cell | lumped1 | 0.300 | Δx = 500 m | 81940 | 360 | 8 | 40.9 | 7.3 | 48.8 | 6.09 | 28.12 % | 11.91 % |
| hill | flexOPT OPT5 cut-cell | lumped2 | 0.300 | Δx = 500 m | 81940 | 360 | 8 | 41.1 | 8.2 | 50.0 | 6.09 | 0.67 % | 2.51 % |
| hill | flexOPT OPT5 cut-cell | lumped2 | 0.600 | Δx = 500 m | 81940 | 180 | 8 | 35.3 | 3.0 | 39.0 | 8.42 | 0.92 % | 2.70 % |
| tilt0 | SPECFEM2D (NGLL 5) | explicit | – | element 2.0 km | 77602.0 | 1528.0 | 1 | 0.2 | 3.8 | 4.0 | – | 0.22 % | 0.12 % |
| tilt0 | SPECFEM2D (NGLL 5) | explicit | – | element 1.0 km | NaN | NaN | 1 | – | – | 24.0 | – | 0.01 % | 0.01 % |
| tilt0 | SPECFEM2D (NGLL 5) | explicit | – | element 0.5 km | NaN | NaN | 1 | – | – | 154.0 | – | 0.00 % | 0.00 % |
| tilt0 | flexOPT OPT3 cut-cell | lu | 0.071 | Δx = 500 m | 79048 | 1528 | 1 | 110.9 | 27.7 | 139.3 | 5.47 | 22.32 % | 9.41 % |
| tilt0 | flexOPT OPT3 cut-cell | lu | 0.071 | Δx = 500 m | 79048 | 1528 | 8 | 27.8 | 27.3 | 55.8 | 4.67 | 22.32 % | 9.41 % |
| tilt0 | flexOPT OPT3 cut-cell | lu | 0.071 | Δx = 375 m | 140392 | 2037 | 8 | 28.8 | 64.2 | 93.7 | 7.50 | 13.65 % | 5.07 % |
| tilt0 | flexOPT OPT3 cut-cell | lu | 0.071 | Δx = 250 m | 311688 | 3055 | 8 | 33.6 | 229.3 | 263.6 | 15.84 | 6.25 % | 2.12 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped1 | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 25.9 | 4.8 | 31.3 | 3.86 | 12.62 % | 10.95 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped1 | 0.600 | Δx = 500 m | 79048 | 180 | 8 | 21.4 | 1.2 | 23.3 | 3.87 | 10.18 % | 8.80 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped1 | 0.900 | Δx = 500 m | 79048 | 120 | 8 | 21.2 | 0.9 | 22.8 | 3.98 | 7.30 % | 5.70 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2 | 0.071 | Δx = 500 m | 79048 | 1528 | 8 | 26.5 | 14.1 | 41.2 | 4.56 | 20.77 % | 8.80 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2 | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 21.8 | 3.0 | 25.5 | 4.56 | 21.00 % | 8.57 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2 | 0.600 | Δx = 500 m | 79048 | 180 | 8 | 21.5 | 1.5 | 23.7 | 4.56 | 21.26 % | 8.65 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2 | 0.900 | Δx = 500 m | 79048 | 120 | 8 | 21.6 | 1.0 | 23.3 | 4.56 | 21.56 % | 9.07 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2 | 0.900 | Δx = 375 m | 140392 | 160 | 8 | 26.9 | 4.7 | 32.3 | 4.82 | 13.66 % | 4.62 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2 | 0.900 | Δx = 250 m | 311688 | 240 | 8 | 30.1 | 10.1 | 40.9 | 7.77 | 6.26 % | 2.09 % |
| tilt0 | flexOPT OPT5 cut-cell | lu | 0.071 | Δx = 500 m | 79048 | 1528 | 8 | 41.6 | 81.7 | 123.9 | 8.05 | 2.48 % | 0.70 % |
| tilt0 | flexOPT OPT5 cut-cell | lu | 0.150 | Δx = 500 m | 79048 | 720 | 8 | 41.4 | 40.2 | 82.3 | 7.39 | 2.50 % | 0.70 % |
| tilt0 | flexOPT OPT5 cut-cell | lu | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 35.8 | 19.7 | 56.3 | 7.39 | 2.50 % | 0.70 % |
| tilt0 | flexOPT OPT5 cut-cell | lu | 0.600 | Δx = 500 m | 79048 | 180 | 8 | 35.1 | 10.2 | 46.0 | 7.70 | 2.51 % | 0.71 % |
| tilt0 | flexOPT OPT5 cut-cell | lu | 0.071 | Δx = 375 m | 140392 | 2037 | 8 | 45.0 | 210.1 | 255.9 | 12.52 | 1.72 % | 1.33 % |
| tilt0 | flexOPT OPT5 cut-cell | lu | 0.071 | Δx = 250 m | 311688 | 3055 | 8 | 60.7 | 1041.9 | 1103.3 | 19.78 | 0.38 % | 0.14 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped1 | 0.150 | Δx = 500 m | 79048 | 720 | 8 | 38.1 | 11.8 | 50.6 | 6.53 | 29.59 % | 13.97 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped1 | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 33.7 | 4.8 | 39.2 | 6.53 | 28.92 % | 13.42 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped1 | 0.600 | Δx = 500 m | 79048 | 180 | 8 | 33.8 | 2.6 | 37.0 | 6.68 | 26.23 % | 11.27 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.071 | Δx = 500 m | 79048 | 1528 | 8 | 50.8 | 26.3 | 77.8 | 7.21 | 0.62 % | 0.68 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.150 | Δx = 500 m | 79048 | 720 | 8 | 46.2 | 11.5 | 58.4 | 7.21 | 0.64 % | 0.68 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 45.9 | 5.8 | 52.3 | 7.21 | 0.68 % | 0.68 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.450 | Δx = 500 m | 79048 | 240 | 8 | 45.5 | 4.0 | 50.2 | 8.62 | 0.78 % | 0.68 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.600 | Δx = 500 m | 79048 | 180 | 8 | 45.4 | 2.9 | 49.0 | 8.62 | 0.93 % | 0.69 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.750 | Δx = 500 m | 79048 | 144 | 8 | 46.0 | 2.4 | 49.1 | 8.62 | 1.15 % | 0.71 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.900 | Δx = 500 m | 79048 | 120 | 8 | 45.9 | 2.1 | 48.6 | 8.62 | 1.42 % | 0.81 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.900 | Δx = 375 m | 140392 | 160 | 8 | 43.1 | 7.2 | 51.0 | 8.71 | 1.48 % | 1.17 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.450 | Δx = 250 m | 311688 | 480 | 8 | 49.3 | 32.8 | 82.8 | 15.63 | 0.32 % | 0.19 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.600 | Δx = 250 m | 311688 | 360 | 8 | 46.0 | 23.1 | 69.7 | 15.63 | 0.33 % | 0.19 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.900 | Δx = 250 m | 311688 | 240 | 8 | 47.2 | 15.7 | 63.6 | 15.63 | 0.35 % | 1536332.38 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped4 | 0.150 | Δx = 500 m | 79048 | 720 | 8 | 254.6 | 18.0 | 273.3 | 6.57 | 2.48 % | 0.71 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped4 | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 226.5 | 7.9 | 235.1 | 6.57 | 2.48 % | 0.71 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped4 | 0.600 | Δx = 500 m | 79048 | 180 | 8 | 241.9 | 6.4 | 249.0 | 5.46 | 2.50 % | 0.70 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped4 | 0.600 | Δx = 250 m | 311688 | 360 | 8 | 737.1 | 33.2 | 771.0 | 15.63 | 0.38 % | 0.15 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped8 | 0.150 | Δx = 500 m | 79048 | 720 | 8 | 243.8 | 26.2 | 270.7 | 6.30 | 2.50 % | 0.70 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped8 | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 221.7 | 12.1 | 234.5 | 6.30 | 2.50 % | 0.70 % |
