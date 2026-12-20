| case | code | march | CFL | resolution | DOF | steps | threads | prep. [s] | march [s] | total [s] | max RSS [GB] | err deep | err shallow |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| hill | SPECFEM2D (NGLL 5) | explicit | – | element 2.0 km | 77602.0 | 1528.0 | 1 | 1.2 | 3.8 | 5.0 | – | 0.57 % | 1.54 % |
| hill | SPECFEM2D (NGLL 5) | explicit | – | element 1.0 km | NaN | NaN | 1 | – | – | 24.0 | – | 0.08 % | 0.28 % |
| hill | SPECFEM2D (NGLL 5) | explicit | – | element 0.5 km | NaN | NaN | 1 | – | – | 154.0 | – | 0.00 % | 0.00 % |
| hill | flexOPT OPT3 cut-cell | lu | 0.071 | Δx = 500 m | 81940 | 1528 | 8 | 72.4 | 29.5 | 102.6 | 5.23 | 21.41 % | 7.83 % |
| hill | flexOPT OPT3 cut-cell | lumped1 | 0.300 | Δx = 500 m | 81940 | 360 | 8 | 71.9 | 4.8 | 77.4 | 4.23 | 12.33 % | 10.13 % |
| hill | flexOPT OPT3 cut-cell | lumped1 | 0.600 | Δx = 500 m | 81940 | 180 | 8 | 59.4 | 1.3 | 61.4 | 4.23 | 9.95 % | 8.21 % |
| hill | flexOPT OPT3 cut-cell | lumped2 | 0.300 | Δx = 500 m | 81940 | 360 | 8 | 70.0 | 5.4 | 76.1 | 4.07 | 20.14 % | 7.30 % |
| hill | flexOPT OPT3 cut-cell | lumped2 | 0.600 | Δx = 500 m | 81940 | 180 | 8 | 57.6 | 1.5 | 59.7 | 4.07 | 20.40 % | 7.36 % |
| hill | flexOPT OPT3 cut-cell | lumped2 | 0.900 | Δx = 500 m | 81940 | 120 | 8 | 57.4 | 1.2 | 59.2 | 4.52 | 20.69 % | 7.69 % |
| hill | flexOPT OPT3 cut-cell | lumped2-gpu | 0.300 | Δx = 500 m | 81940 | 360 | 8 | 120.1 | 1.8 | 144.5 | 4.21 | 20.14 % | 7.30 % |
| hill | flexOPT OPT3 cut-cell | lumped2-gpu | 0.600 | Δx = 500 m | 81940 | 180 | 8 | 93.7 | 1.0 | 95.6 | 4.32 | 20.40 % | 7.36 % |
| hill | flexOPT OPT3 cut-cell | lumped2-gpu | 0.900 | Δx = 500 m | 81940 | 120 | 8 | 93.6 | 0.7 | 95.2 | 4.42 | 20.69 % | 7.69 % |
| hill | flexOPT OPT5 cut-cell | lu | 0.071 | Δx = 500 m | 81940 | 1528 | 8 | 89.3 | 81.3 | 171.3 | 7.87 | 2.37 % | 1.54 % |
| hill | flexOPT OPT5 cut-cell | lumped1 | 0.300 | Δx = 500 m | 81940 | 360 | 8 | 88.7 | 7.4 | 96.7 | 6.62 | 28.12 % | 11.91 % |
| hill | flexOPT OPT5 cut-cell | lumped2 | 0.300 | Δx = 500 m | 81940 | 360 | 8 | 84.5 | 8.4 | 93.6 | 6.22 | 0.67 % | 2.51 % |
| hill | flexOPT OPT5 cut-cell | lumped2 | 0.600 | Δx = 500 m | 81940 | 180 | 8 | 72.3 | 3.1 | 76.0 | 6.37 | 0.92 % | 2.70 % |
| hill | flexOPT OPT5 cut-cell | lumped2-gpu | 0.300 | Δx = 500 m | 81940 | 360 | 8 | 148.4 | 3.0 | 176.5 | 6.09 | 0.67 % | 2.51 % |
| hill | flexOPT OPT5 cut-cell | lumped2-gpu | 0.600 | Δx = 500 m | 81940 | 180 | 8 | 116.9 | 1.5 | 119.4 | 6.56 | 0.92 % | 2.70 % |
| tilt0 | SPECFEM2D (NGLL 5) | explicit | – | element 2.0 km | 77602.0 | 1528.0 | 1 | 0.2 | 3.8 | 4.0 | – | 0.22 % | 0.12 % |
| tilt0 | SPECFEM2D (NGLL 5) | explicit | – | element 1.0 km | NaN | NaN | 1 | – | – | 24.0 | – | 0.01 % | 0.01 % |
| tilt0 | SPECFEM2D (NGLL 5) | explicit | – | element 0.5 km | NaN | NaN | 1 | – | – | 154.0 | – | 0.00 % | 0.00 % |
| tilt0 | flexOPT OPT3 cut-cell | lu | 0.071 | Δx = 500 m | 79048 | 1528 | 1 | 110.9 | 27.7 | 139.3 | 5.47 | 22.32 % | 9.41 % |
| tilt0 | flexOPT OPT3 cut-cell | lu | 0.071 | Δx = 500 m | 79048 | 1528 | 8 | 75.6 | 27.2 | 103.6 | 5.14 | 22.32 % | 9.41 % |
| tilt0 | flexOPT OPT3 cut-cell | lu | 0.071 | Δx = 375 m | 140392 | 2037 | 8 | 75.3 | 65.1 | 141.1 | 7.66 | 13.65 % | 5.07 % |
| tilt0 | flexOPT OPT3 cut-cell | lu | 0.071 | Δx = 250 m | 311688 | 3055 | 8 | 77.0 | 229.5 | 307.1 | 16.28 | 6.25 % | 2.12 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped1 | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 70.9 | 4.8 | 76.4 | 4.14 | 12.62 % | 10.95 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped1 | 0.600 | Δx = 500 m | 79048 | 180 | 8 | 58.8 | 1.2 | 60.7 | 4.14 | 10.18 % | 8.80 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped1 | 0.900 | Δx = 500 m | 79048 | 120 | 8 | 58.6 | 0.9 | 60.1 | 4.17 | 7.30 % | 5.70 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2 | 0.071 | Δx = 500 m | 79048 | 1528 | 8 | 73.3 | 14.1 | 88.2 | 5.03 | 20.77 % | 8.80 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2 | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 60.7 | 2.8 | 64.4 | 5.21 | 21.00 % | 8.57 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2 | 0.600 | Δx = 500 m | 79048 | 180 | 8 | 60.6 | 1.5 | 62.9 | 5.21 | 21.26 % | 8.65 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2 | 0.900 | Δx = 500 m | 79048 | 120 | 8 | 60.6 | 1.0 | 62.4 | 5.21 | 21.56 % | 9.07 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2 | 0.900 | Δx = 375 m | 140392 | 160 | 8 | 71.5 | 4.8 | 77.0 | 5.10 | 13.66 % | 4.62 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2 | 0.900 | Δx = 250 m | 311688 | 240 | 8 | 73.9 | 9.9 | 84.5 | 8.11 | 6.26 % | 2.09 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2-gpu | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 82.0 | 1.1 | 98.7 | 4.02 | 21.00 % | 8.57 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2-gpu | 0.600 | Δx = 500 m | 79048 | 180 | 8 | 63.9 | 0.7 | 65.2 | 4.09 | 21.26 % | 8.65 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2-gpu | 0.900 | Δx = 500 m | 79048 | 120 | 8 | 63.7 | 0.5 | 64.8 | 4.24 | 21.56 % | 9.07 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2-gpu | 0.900 | Δx = 375 m | 140392 | 160 | 8 | 83.4 | 0.7 | 99.6 | 5.25 | 13.66 % | 4.62 % |
| tilt0 | flexOPT OPT3 cut-cell | lumped2-gpu | 0.900 | Δx = 250 m | 311688 | 240 | 8 | 131.8 | 2.3 | 157.5 | 7.97 | 6.26 % | 2.09 % |
| tilt0 | flexOPT OPT5 cut-cell | lu | 0.071 | Δx = 500 m | 79048 | 1528 | 8 | 89.3 | 80.7 | 170.7 | 8.13 | 2.48 % | 0.70 % |
| tilt0 | flexOPT OPT5 cut-cell | lu | 0.150 | Δx = 500 m | 79048 | 720 | 8 | 86.8 | 40.4 | 127.9 | 7.80 | 2.50 % | 0.70 % |
| tilt0 | flexOPT OPT5 cut-cell | lu | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 71.4 | 19.5 | 91.7 | 7.80 | 2.50 % | 0.70 % |
| tilt0 | flexOPT OPT5 cut-cell | lu | 0.600 | Δx = 500 m | 79048 | 180 | 8 | 71.1 | 10.3 | 82.1 | 7.84 | 2.51 % | 0.71 % |
| tilt0 | flexOPT OPT5 cut-cell | lu | 0.071 | Δx = 375 m | 140392 | 2037 | 8 | 88.7 | 209.7 | 299.1 | 12.39 | 1.72 % | 1.33 % |
| tilt0 | flexOPT OPT5 cut-cell | lu | 0.071 | Δx = 250 m | 311688 | 3055 | 8 | 104.3 | 1047.2 | 1152.1 | 23.28 | 0.38 % | 0.14 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped1 | 0.150 | Δx = 500 m | 79048 | 720 | 8 | 84.7 | 11.8 | 97.2 | 6.56 | 29.59 % | 13.97 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped1 | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 72.0 | 5.0 | 77.6 | 8.44 | 28.92 % | 13.42 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped1 | 0.600 | Δx = 500 m | 79048 | 180 | 8 | 72.1 | 2.5 | 75.3 | 8.44 | 26.23 % | 11.27 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.071 | Δx = 500 m | 79048 | 1528 | 8 | 86.1 | 26.5 | 113.3 | 7.12 | 0.62 % | 0.68 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.150 | Δx = 500 m | 79048 | 720 | 8 | 73.3 | 11.5 | 85.5 | 7.20 | 0.64 % | 0.68 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 72.7 | 5.8 | 79.3 | 7.20 | 0.68 % | 0.68 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.450 | Δx = 500 m | 79048 | 240 | 8 | 72.9 | 4.0 | 77.6 | 7.20 | 0.78 % | 0.68 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.600 | Δx = 500 m | 79048 | 180 | 8 | 73.0 | 3.0 | 76.6 | 8.40 | 0.93 % | 0.69 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.750 | Δx = 500 m | 79048 | 144 | 8 | 73.1 | 2.4 | 76.3 | 8.40 | 1.15 % | 0.71 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.900 | Δx = 500 m | 79048 | 120 | 8 | 72.6 | 2.1 | 75.4 | 8.48 | 1.42 % | 0.81 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.900 | Δx = 375 m | 140392 | 160 | 8 | 85.0 | 7.3 | 93.0 | 8.63 | 1.48 % | 1.17 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.450 | Δx = 250 m | 311688 | 480 | 8 | 94.3 | 32.8 | 127.8 | 16.20 | 0.32 % | 0.19 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.600 | Δx = 250 m | 311688 | 360 | 8 | 82.7 | 23.1 | 106.5 | 16.20 | 0.33 % | 0.19 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2 | 0.900 | Δx = 250 m | 311688 | 240 | 8 | 82.7 | 15.7 | 99.0 | 16.20 | 0.35 % | 1536151.37 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2-gpu | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 95.5 | 1.6 | 112.7 | 6.02 | 0.68 % | 0.68 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2-gpu | 0.600 | Δx = 500 m | 79048 | 180 | 8 | 77.7 | 0.8 | 79.2 | 6.87 | 0.93 % | 0.69 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2-gpu | 0.900 | Δx = 500 m | 79048 | 120 | 8 | 76.5 | 0.5 | 77.6 | 8.39 | 1.42 % | 792.95 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2-gpu | 0.600 | Δx = 375 m | 140392 | 240 | 8 | 152.3 | 2.2 | 173.5 | 7.78 | 1.38 % | 1.13 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2-gpu | 0.750 | Δx = 375 m | 140392 | 192 | 8 | 113.9 | 1.1 | 116.0 | 8.59 | 1.42 % | 1.14 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2-gpu | 0.900 | Δx = 375 m | 140392 | 160 | 8 | 120.4 | 1.8 | 139.3 | 8.33 | 1.48 % | 2493.15 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2-gpu | 0.450 | Δx = 250 m | 311688 | 480 | 8 | 159.1 | 9.7 | 191.5 | 14.89 | 0.33 % | 0.19 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped2-gpu | 0.600 | Δx = 250 m | 311688 | 360 | 8 | 135.0 | 7.0 | 142.9 | 15.39 | 0.33 % | 0.19 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped4 | 0.150 | Δx = 500 m | 79048 | 720 | 8 | 254.6 | 18.0 | 273.3 | 6.57 | 2.48 % | 0.71 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped4 | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 226.5 | 7.9 | 235.1 | 6.57 | 2.48 % | 0.71 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped4 | 0.600 | Δx = 500 m | 79048 | 180 | 8 | 241.9 | 6.4 | 249.0 | 5.46 | 2.50 % | 0.70 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped4 | 0.600 | Δx = 250 m | 311688 | 360 | 8 | 737.1 | 33.2 | 771.0 | 15.63 | 0.38 % | 0.15 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped8 | 0.150 | Δx = 500 m | 79048 | 720 | 8 | 243.8 | 26.2 | 270.7 | 6.30 | 2.50 % | 0.70 % |
| tilt0 | flexOPT OPT5 cut-cell | lumped8 | 0.300 | Δx = 500 m | 79048 | 360 | 8 | 221.7 | 12.1 | 234.5 | 6.30 | 2.50 % | 0.70 % |
| tilt10 | SPECFEM2D (NGLL 5) | explicit | – | element 2.0 km | 88770.0 | 1528.0 | 1 | – | 4.8 | – | – | 0.96 % | 0.72 % |
| tilt10 | flexOPT OPT3 cut-cell | lumped2 | 0.300 | Δx = 500 m | 108936 | 360 | 8 | 30.2 | 6.2 | 37.4 | 4.38 | 19.80 % | 9.31 % |
| tilt10 | flexOPT OPT3 cut-cell | lumped2 | 0.600 | Δx = 500 m | 108936 | 180 | 8 | 25.6 | 1.9 | 28.5 | 4.40 | 20.01 % | 9.38 % |
| tilt10 | flexOPT OPT5 cut-cell | lumped2 | 0.300 | Δx = 500 m | 108936 | 360 | 8 | 44.4 | 9.8 | 54.9 | 7.82 | 2.79 % | 3.21 % |
| tilt10 | flexOPT OPT5 cut-cell | lumped2 | 0.600 | Δx = 500 m | 108936 | 180 | 8 | 40.2 | 3.8 | 44.7 | 7.83 | 2.83 % | 3.33 % |
| tilt10 | flexOPT OPT5 staircase | lumped2 | 0.600 | Δx = 500 m | 108936 | 180 | 8 | 108.8 | 10.5 | 120.7 | 6.46 | 13.97 % | 30.67 % |
| tilt20 | SPECFEM2D (NGLL 5) | explicit | – | element 2.0 km | 98610.0 | 1528.0 | 1 | – | 5.7 | – | – | 1.77 % | 0.94 % |
| tilt20 | flexOPT OPT3 cut-cell | lumped2 | 0.300 | Δx = 500 m | 134708 | 360 | 8 | 42.1 | 10.5 | 53.3 | 5.16 | 17.36 % | 8.37 % |
| tilt20 | flexOPT OPT3 cut-cell | lumped2 | 0.600 | Δx = 500 m | 134708 | 180 | 8 | 35.1 | 4.0 | 39.7 | 5.16 | 17.48 % | 8.38 % |
| tilt20 | flexOPT OPT5 cut-cell | lumped2 | 0.300 | Δx = 500 m | 134708 | 360 | 8 | 105.0 | 17.2 | 123.2 | 8.14 | 3.88 % | 3.16 % |
| tilt20 | flexOPT OPT5 cut-cell | lumped2 | 0.600 | Δx = 500 m | 134708 | 180 | 8 | 100.9 | 7.5 | 109.4 | 11.22 | 3.81 % | 3.22 % |
| tilt20 | flexOPT OPT5 staircase | lumped2 | 0.600 | Δx = 500 m | 134708 | 180 | 8 | 107.9 | 10.6 | 119.6 | 7.12 | 17.06 % | 28.80 % |
| tilt30 | SPECFEM2D (NGLL 5) | explicit | – | element 2.0 km | 108410.0 | 1528.0 | 1 | – | 5.9 | – | – | 1.78 % | 0.69 % |
| tilt30 | flexOPT OPT3 cut-cell | lumped2 | 0.300 | Δx = 500 m | 153066 | 360 | 8 | 43.9 | 11.5 | 56.5 | 5.57 | 14.22 % | 10.47 % |
| tilt30 | flexOPT OPT3 cut-cell | lumped2 | 0.600 | Δx = 500 m | 153066 | 180 | 8 | 36.7 | 4.3 | 42.1 | 5.57 | 14.29 % | 10.49 % |
| tilt30 | flexOPT OPT5 cut-cell | lumped2 | 0.300 | Δx = 500 m | 153066 | 360 | 8 | 108.5 | 20.8 | 130.3 | 9.05 | 3.73 % | 9.96 % |
| tilt30 | flexOPT OPT5 cut-cell | lumped2 | 0.600 | Δx = 500 m | 153066 | 180 | 8 | 101.3 | 8.7 | 110.9 | 9.06 | 3.63 % | 10.58 % |
| tilt30 | flexOPT OPT5 cut-cell | lumped2 | 0.600 | Δx = 375 m | 271600 | 240 | 8 | 56.8 | 14.4 | 71.8 | 11.47 | 1.49 % | 3.16 % |
| tilt30 | flexOPT OPT5 cut-cell | lumped2 | 0.600 | Δx = 250 m | 604476 | 360 | 8 | 195.0 | 77.9 | 273.6 | 24.84 | 0.82 % | 1.10 % |
| tilt30 | flexOPT OPT5 staircase | lumped2 | 0.600 | Δx = 500 m | 153066 | 180 | 8 | 57.3 | 9.5 | 67.9 | 8.17 | 17.41 % | 31.96 % |
