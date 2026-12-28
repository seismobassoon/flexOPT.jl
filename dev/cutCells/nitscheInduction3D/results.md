# Results: curved interface, adjoint on a tilted interface, comparison with emg3d

```
theta=0 R=8 N=17 C=320 m|A|=64 Nitsche                     : courant roche 38.28 %, mer 26.83 % ; A 0.734 %
theta=0 R=8 N=17 C=320 m|A|=64 Nitsche sans suivre A       : courant roche 38.29 %, mer 86.91 % ; A 0.731 %
theta=0 R=8 N=17 C=320 m|A|=64 sigma aux noeuds            : courant roche 46.36 %, mer 264.20 % ; A 10.137 %
theta=0 R=8 N=25 C=320 m|A|=64 Nitsche                     : courant roche 7.01 %, mer 16.42 % ; A 0.376 %
theta=0 R=8 N=25 C=320 m|A|=64 Nitsche sans suivre A       : courant roche 7.02 %, mer 60.06 % ; A 0.380 %
theta=0 R=8 N=25 C=320 m|A|=64 sigma aux noeuds            : courant roche 44.94 %, mer 222.35 % ; A 6.621 %
theta=0 R=8 N=33 C=320 m|A|=64 Nitsche                     : courant roche 3.60 %, mer 9.78 % ; A 0.161 %
theta=0 R=8 N=33 C=320 m|A|=64 Nitsche sans suivre A       : courant roche 3.61 %, mer 43.16 % ; A 0.203 %
theta=0 R=8 N=33 C=320 m|A|=64 sigma aux noeuds            : courant roche 46.90 %, mer 197.39 % ; A 4.741 %
asymetrie 1.3e-01, 196 inconnues
theta=30 cote 1, noeud a -0.5 maille de l'interface : adjoint 1.481694e+00, differences finies 1.481694e+00, ecart 3.2e-08 ; meme matrice 1.83e+00 ; linearite 7.6e-12
theta=30 cote 1, noeud a -2.6 maille de l'interface : adjoint 5.049340e+00, differences finies 5.049339e+00, ecart 2.3e-07 ; meme matrice 5.03e+00 ; linearite 1.5e-12
theta=30 cote 2, noeud a 0.5 maille de l'interface : adjoint 7.452281e-02, differences finies 7.452282e-02, ecart 4.9e-08 ; meme matrice 1.29e-01 ; linearite 1.2e-12
theta=30 cote 2, noeud a 2.4 maille de l'interface : adjoint 3.021561e-03, differences finies 3.021565e-03, ecart 1.5e-06 ; meme matrice 1.83e-02 ; linearite 1.0e-12
asymetrie 1.3e-01, 196 inconnues
theta=15 cote 1, noeud a -0.6 maille de l'interface : adjoint 3.441380e+00, differences finies 3.441380e+00, ecart 1.6e-07 ; meme matrice 4.78e+00 ; linearite 4.7e-12
theta=15 cote 1, noeud a -2.5 maille de l'interface : adjoint 2.008588e+00, differences finies 2.008588e+00, ecart 4.8e-08 ; meme matrice -1.41e-01 ; linearite 1.1e-12
theta=15 cote 2, noeud a 0.6 maille de l'interface : adjoint -6.428567e-02, differences finies -6.428567e-02, ecart 1.3e-08 ; meme matrice -5.15e-02 ; linearite 1.3e-12
theta=15 cote 2, noeud a 2.1 maille de l'interface : adjoint -1.532534e-03, differences finies -1.532531e-03, ecart 2.2e-06 ; meme matrice -5.92e-02 ; linearite 1.1e-12
emg3d theta=0 h=6 (9^3 noeuds libres, LU 2 s) ref F128.bin : Nitsche roche 1.33 % (max 1.50), mer 43.75 % (max 41.59) ; sigma aux noeuds roche 7.09 % (max 7.14), mer 226.56 % (max 281.11)
  h=6 F64.bin contre la reference la plus fine : roche 0.44 % (max 1.01), mer 0.87 % (max 0.88)
emg3d theta=0 h=6 (9^3 noeuds libres, LU 2 s) ref F64.bin : Nitsche roche 1.33 % (max 1.46), mer 44.22 % (max 42.15) ; sigma aux noeuds roche 7.08 % (max 7.08), mer 226.77 % (max 281.19)
emg3d theta=0 h=4 (13^3 noeuds libres, LU 5 s) ref F128.bin : Nitsche roche 2.17 % (max 3.11), mer 14.97 % (max 18.35) ; sigma aux noeuds roche 8.16 % (max 11.77), mer 182.49 % (max 324.01)
  h=4 F64.bin contre la reference la plus fine : roche 0.42 % (max 1.00), mer 0.97 % (max 1.00)
emg3d theta=0 h=4 (13^3 noeuds libres, LU 5 s) ref F64.bin : Nitsche roche 2.17 % (max 3.06), mer 15.63 % (max 19.03) ; sigma aux noeuds roche 8.15 % (max 11.67), mer 182.46 % (max 323.63)
emg3d theta=15 h=6 (9^3 noeuds libres, LU 2 s) ref R128.bin : Nitsche roche 4.56 % (max 5.37), mer 17.46 % (max 14.60) ; sigma aux noeuds roche 20.28 % (max 21.17), mer 180.86 % (max 292.67)
  h=6 R64.bin contre la reference la plus fine : roche 2.29 % (max 3.11), mer 4.06 % (max 3.58)
emg3d theta=15 h=6 (9^3 noeuds libres, LU 2 s) ref R64.bin : Nitsche roche 6.58 % (max 6.78), mer 21.41 % (max 26.28) ; sigma aux noeuds roche 17.51 % (max 18.08), mer 156.05 % (max 221.93)
  h=6 R64h.bin contre la reference la plus fine : roche 1.26 % (max 1.12), mer 18.81 % (max 19.04)
emg3d theta=15 h=6 (9^3 noeuds libres, LU 2 s) ref R64h.bin : Nitsche roche 3.76 % (max 4.39), mer 20.22 % (max 21.38) ; sigma aux noeuds roche 21.68 % (max 23.46), mer 169.34 % (max 289.35)
emg3d theta=15 h=4 (13^3 noeuds libres, LU 6 s) ref R128.bin : Nitsche roche 4.37 % (max 6.99), mer 18.03 % (max 35.01) ; sigma aux noeuds roche 14.89 % (max 24.88), mer 135.10 % (max 257.79)
  h=4 R64.bin contre la reference la plus fine : roche 4.40 % (max 9.64), mer 4.01 % (max 3.62)
emg3d theta=15 h=4 (13^3 noeuds libres, LU 6 s) ref R64.bin : Nitsche roche 8.60 % (max 11.83), mer 30.30 % (max 63.07) ; sigma aux noeuds roche 12.05 % (max 20.25), mer 99.60 % (max 165.42)
  h=4 R64h.bin contre la reference la plus fine : roche 1.79 % (max 3.34), mer 20.57 % (max 25.68)
emg3d theta=15 h=4 (13^3 noeuds libres, LU 6 s) ref R64h.bin : Nitsche roche 1.32 % (max 2.03), mer 20.34 % (max 23.50) ; sigma aux noeuds roche 16.72 % (max 22.78), mer 154.47 % (max 312.94)
emg3d theta=0 h=3 (17^3 noeuds libres, LU 14 s) ref F128.bin : Nitsche roche 1.43 % (max 2.17), mer 3.15 % (max 4.16) ; sigma aux noeuds roche 8.84 % (max 16.57), mer 165.97 % (max 389.87)
emg3d theta=15 h=3 : reference r128a.bin (same run as R128, other normalisation)
emg3d theta=15 h=3 (17^3 noeuds libres, LU 29 s) ref r128a.bin : Nitsche roche 4.18 % (max 8.50), mer 8.68 % (max 18.76) ; sigma aux noeuds roche 10.22 % (max 19.19), mer 91.45 % (max 185.64)
```
