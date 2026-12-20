# 3-D ghost runs, first pass (20 Dec 2026, 16:20-17:25 CET, load ~12; band-5 E with all rows)
# cost3DAnalysis.jl output before the timing reruns (runGhost3DTimes.sh) overwrote the *_ghost.log files.
| code | resolution | CFL | DOF | steps | threads | prep. [s] | march [s] | total [s] | max RSS [GB] | err deep | err shallow |
| flexOPT OPT3 ghosts flat3D | 500 m | 0.30 | 353934 | 240 | 8 | 16.8 | 4.2 | 151.3 | 5.42 | 3.73 % | 3.11 % |
| flexOPT OPT3 ghosts flat3D | 375 m | 0.30 | 607257 | 320 | 8 | 32.1 | 7.0 | 179.6 | 5.13 | 2.18 % | 1.86 % |
| flexOPT OPT3 ghosts flat3D | 250 m | 0.30 | 1517250 | 480 | 8 | 47.6 | 15.7 | 208.0 | 6.73 | 0.99 % | 0.79 % |
| flexOPT OPT5 ghosts flat3D | 500 m | 0.30 | 353934 | 240 | 8 | 78.5 | 8.4 | 541.6 | 10.85 | 0.48 % | 0.22 % |
| flexOPT OPT5 ghosts flat3D | 375 m | 0.30 | 607257 | 320 | 8 | 77.3 | 17.3 | 492.9 | 12.26 | 0.37 % | 0.27 % |
| flexOPT OPT3 ghosts layer3D harm | 500 m | 0.30 | 353934 | 240 | 8 | 18.5 | 2.9 | 166.6 | 5.25 | 4.45 % | 3.48 % |
| flexOPT OPT3 ghosts layer3D harm | 375 m | 0.30 | 607257 | 320 | 8 | 20.7 | 5.2 | 438.9 | 6.09 | 2.97 % | 2.08 % |
| flexOPT OPT5 ghosts layer3D harm | 500 m | 0.30 | 353934 | 240 | 8 | 62.2 | 6.6 | 434.1 | 13.30 | 0.84 % | 0.49 % |
| flexOPT OPT5 ghosts layer3D harm | 375 m | 0.30 | 607257 | 320 | 8 | 73.7 | 17.9 | 574.0 | 17.05 | 0.59 % | 0.38 % |
