# Final Evaluation Report — Planar FEM + All-MAS PyOM

- FEM TSV rows: 121
- Planar PyOM sweep rows: 20496
- All-MAS PyOM sweep rows: 221188

## 1. Planar FEM vs PyOM (6 tests × up to 20 freqs × 1848 model combos)

### One_Turn_ER_No_Fringing

| freq [Hz] | FEM [W] | PyOM default [W] | best PyOM [W] |
|---|---|---|---|
| 1 | 58.43 | 45.70 | 68.55 |
| 10000 | 65.32 | 47.07 | 68.60 |
| 20000 | 70.28 | — | — |
| 30000 | 74.80 | — | — |
| 40000 | 79.14 | — | — |
| 50000 | 84.83 | — | — |
| 60000 | 90.72 | — | — |
| 70000 | 96.21 | — | — |
| 80000 | 102.10 | — | — |
| 90000 | 107.16 | — | — |
| 100000 | 113.32 | 108.84 | — |
| 200000 | 158.24 | — | — |
| 300000 | 193.64 | — | — |
| 400000 | 221.03 | — | — |
| 500000 | 247.93 | — | — |
| 600000 | 278.61 | — | — |
| 700000 | 293.26 | — | — |
| 800000 | 312.92 | — | — |
| 900000 | 337.56 | — | — |
| 1000000 | 348.34 | 349.09 | — |

**Best-matching combo**: `skin=Ferreira prox=Lammeraner field=BinnsLawrenson fringing=Roshen` (score 0.104 over 2 freqs)


### One_Turn_Fringing

| freq [Hz] | FEM [W] | PyOM default [W] | best PyOM [W] |
|---|---|---|---|
| 1 | 91.51 | 93.49 | 93.49 |
| 10000 | 206.19 | 93.78 | 209.89 |
| 20000 | 263.14 | — | — |
| 30000 | 300.35 | — | — |
| 40000 | 328.28 | — | — |
| 50000 | 351.54 | — | — |
| 60000 | 370.94 | — | — |
| 70000 | 387.71 | — | — |
| 80000 | 403.16 | — | — |
| 90000 | 417.67 | — | — |
| 100000 | 430.12 | 120.98 | — |
| 200000 | 543.57 | — | — |
| 300000 | 644.56 | — | — |
| 400000 | 739.66 | — | — |
| 500000 | 840.34 | — | — |
| 600000 | 942.22 | — | — |
| 700000 | 1042.68 | — | — |
| 800000 | 1122.96 | — | — |
| 900000 | 1204.88 | — | — |
| 1000000 | 1283.69 | 703.05 | — |
| 1500000 | 1253.24 | — | — |

**Best-matching combo**: `skin=Lotfi prox=Lammeraner field=Lammeraner fringing=Albach` (score 0.020 over 2 freqs)


### Sixteen_Turns_Fringing_Close

| freq [Hz] | FEM [W] | PyOM default [W] | best PyOM [W] |
|---|---|---|---|
| 1 | 7.40 | 7.67 | 7.67 |
| 10000 | 86.63 | 46.01 | 46.73 |
| 20000 | 128.48 | — | — |
| 30000 | 160.60 | — | — |
| 40000 | 187.64 | — | — |
| 50000 | 211.63 | — | — |
| 60000 | 233.50 | — | — |
| 70000 | 253.74 | — | — |
| 80000 | 272.60 | — | — |
| 90000 | 290.69 | — | — |
| 100000 | 307.95 | 3751.11 | 3744.00 |
| 200000 | 462.08 | — | — |
| 300000 | 616.20 | — | — |
| 400000 | 773.64 | — | — |
| 500000 | 935.50 | — | — |
| 600000 | 1096.54 | — | — |
| 700000 | 1245.53 | — | — |
| 800000 | 1383.60 | — | — |
| 900000 | 1502.24 | — | — |
| 1000000 | 1622.95 | 114421.12 | 114068.92 |

**Best-matching combo**: `skin=Kutkut prox=Ferreira field=Lammeraner fringing=Roshen` (score 1.851 over 4 freqs)


### Sixteen_Turns_Fringing_Far

| freq [Hz] | FEM [W] | PyOM default [W] | best PyOM [W] |
|---|---|---|---|
| 1 | 7.63 | 8.03 | 8.03 |
| 10000 | 63.87 | 16.20 | 69.80 |
| 20000 | 90.88 | — | — |
| 30000 | 111.55 | — | — |
| 40000 | 129.13 | — | — |
| 50000 | 144.60 | — | — |
| 60000 | 158.71 | — | — |
| 70000 | 171.94 | — | — |
| 80000 | 184.38 | — | — |
| 90000 | 196.16 | — | — |
| 100000 | 207.51 | 805.24 | 6184.25 |
| 200000 | 309.64 | — | — |
| 300000 | 412.58 | — | — |
| 400000 | 518.53 | — | — |
| 500000 | 626.12 | — | — |
| 600000 | 729.62 | — | — |
| 700000 | 827.31 | — | — |
| 800000 | 916.82 | — | — |
| 900000 | 993.99 | — | — |
| 1000000 | 1069.90 | 24374.83 | — |

**Best-matching combo**: `skin=Lotfi prox=Lammeraner field=Lammeraner fringing=Roshen` (score 1.178 over 3 freqs)


### Sixteen_Turns_Interleaving

| freq [Hz] | FEM [W] | PyOM default [W] | best PyOM [W] |
|---|---|---|---|
| 1 | 14.82 | 56.79 | 17.11 |
| 10000 | 22.29 | 56.81 | 17.34 |
| 20000 | 26.11 | — | — |
| 30000 | 29.38 | — | — |
| 40000 | 32.53 | — | — |
| 50000 | 35.69 | — | — |
| 60000 | 38.96 | — | — |
| 70000 | 42.36 | — | — |
| 80000 | 45.92 | — | — |
| 90000 | 49.69 | — | — |
| 100000 | 53.63 | 58.28 | 39.76 |
| 200000 | 103.84 | — | — |
| 300000 | 171.98 | — | — |
| 400000 | 253.53 | — | — |
| 500000 | 333.45 | — | — |
| 600000 | 409.64 | — | — |
| 700000 | 478.91 | — | — |
| 800000 | 541.40 | — | — |
| 900000 | 595.70 | — | — |
| 1000000 | 643.63 | 105.15 | — |

**Best-matching combo**: `skin=Muehlethaler prox=Lammeraner field=Wang fringing=Albach` (score 0.231 over 3 freqs)


### Sixteen_Turns_No_Fringing

| freq [Hz] | FEM [W] | PyOM default [W] | best PyOM [W] |
|---|---|---|---|
| 1 | 5.64 | 5.84 | 5.84 |
| 10000 | 12.68 | 8.04 | 6.77 |
| 20000 | 16.31 | — | — |
| 30000 | 19.55 | — | — |
| 40000 | 22.77 | — | — |
| 50000 | 26.12 | — | — |
| 60000 | 29.66 | — | — |
| 70000 | 33.43 | — | — |
| 80000 | 37.43 | — | — |
| 90000 | 41.68 | — | — |
| 100000 | 46.22 | 216.50 | — |
| 200000 | 104.65 | — | — |
| 300000 | 180.65 | — | — |
| 400000 | 260.40 | — | — |
| 500000 | 332.18 | — | — |
| 600000 | 394.47 | — | — |
| 700000 | 447.08 | — | — |
| 800000 | 493.46 | — | — |
| 900000 | 530.34 | — | — |
| 1000000 | 566.15 | 4431.55 | — |

**Best-matching combo**: `skin=Kutkut prox=Lammeraner field=Lammeraner fringing=Albach` (score 0.332 over 2 freqs)


## 2. Top-model aggregate (frequency in top-5 across planar tests)

**skin** top-5 appearances: Kutkut:8, Ferreira:5, Lotfi:4, Albach:4, Muehlethaler:4

**prox** top-5 appearances: Lammeraner:25, Ferreira:5

**field** top-5 appearances: Lammeraner:13, Wang:7, BinnsLawrenson:5, Albach:5

**fringing** top-5 appearances: Roshen:18, Albach:12

## 3. All-MAS PyOM model spread (no FEM reference)

Processed 94 MAS files at frequencies [-1, 1, 10000, 100000, 1000000].

**Widest model-spread (max/min ratio at 1 MHz):**

| file | max/min | median [W] | min [W] | max [W] |
|---|---|---|---|---|
| concentric_litz_foil.json | 1589471699027.52 | 28.6 | 1.22 | 1.94e+12 |
| toroidal_inductor_rectangular_wires.json | 1161469923241.53 | 1.65e+03 | 75.5 | 8.77e+13 |
| bug_toroidal_several_turns_e_field.json | 188061231028.04 | 10.7 | 0.732 | 1.38e+11 |
| test_coiladviser_web_5_2093.json | 67922907035.44 | 64.8 | 2.35 | 1.6e+11 |
| EQ41_solo3khz.json | 61193593200.83 | 55 | 2.83 | 1.73e+11 |
| Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_No_Fringing.json | 58727941580.03 | 4.42e+03 | 4.46 | 2.62e+11 |
| test_coiladviser_web_4_2064.json | 49009708367.46 | 13.5 | 0.312 | 1.53e+10 |
| Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_Fringing_Far.json | 34903885736.42 | 6.71e+06 | 5.32e+03 | 1.86e+14 |
| test_microsign_encoding.json | 26571460794.76 | 2.13 | 0.304 | 8.08e+09 |
| concentric_transformer_contiguous_rectangular_wire.json | 22703469038.20 | 275 | 0.527 | 1.2e+10 |
| custom_magnetic.json | 9940272976.72 | 0.923 | 0.217 | 2.15e+09 |
| bug_rectangular_toroidal_core.json | 9940272976.72 | 0.923 | 0.217 | 2.15e+09 |
| simple_planar_5_to_1.json | 8316148542.92 | 0.977 | 0.143 | 1.19e+09 |
| Test_Winding_Losses_One_Turn_Planar_Sinusoidal_Fringing.json | 8094665165.26 | 2.64e+04 | 116 | 9.35e+11 |
| simple_planar_imperfect_overlapping.json | 6551768099.74 | 1.07 | 0.185 | 1.21e+09 |
| simple_planar.json | 5191814610.71 | 1.65 | 0.386 | 2e+09 |
| test_mas_autocomplete_json_2_548.json | 2536557746.23 | 0.218 | 0.0755 | 1.91e+08 |
| ladder_planar.json | 877757837.18 | 0.578 | 0.179 | 1.57e+08 |
| negative_losses.json | 573276032.57 | 3.33e+07 | 2.33e+07 | 1.34e+16 |
| Test_Winding_Losses_Sixteen_Turns_Planar_Sinusoidal_No_Fringing_Interleaving.json | 189477387.42 | 105 | 19.4 | 3.68e+09 |

**Narrowest spread (models agree):**

| file | max/min | median [W] |
|---|---|---|
| Test_Winding_Losses_Twelve_Turns_Round_Sinusoidal_No_Interleaving_2.json | 3.27 | 0.619 |
| bug_toroidal_one_turn_h_field.json | 3.90 | 0.0325 |
| Test_Winding_Losses_Twelve_Turns_Round_Sinusoidal_Interleaving.json | 5.01 | 0.203 |
| Test_Winding_Losses_Eight_Turns_Round_Sinusoidal_Rectangular_Column.json | 5.07 | 0.185 |
| Test_Winding_Losses_Twelve_Turns_Round_Sinusoidal_No_Interleaving.json | 5.30 | 0.207 |
| Test_Winding_Losses_Twelve_Turns_Round_Sinusoidal.json | 7.06 | 0.305 |
| Test_Winding_Losses_Ten_Turns_Round_Sinusoidal.json | 8.25 | 0.295 |
| buck_inductor one layer.json | 14.96 | 0.303 |
| concentric_transformer.json | 15.82 | 0.802 |
| Test_Winding_Losses_One_Turn_Round_Sinusoidal.json | 16.02 | 0.00928 |
