# Planar-FEM vs PyOM Evaluation Summary

- FEM rows: 121
- PyOM rows: 20496
- Tests: ['One_Turn_ER_No_Fringing', 'One_Turn_Fringing', 'Sixteen_Turns_Fringing_Close', 'Sixteen_Turns_Fringing_Far', 'Sixteen_Turns_Interleaving', 'Sixteen_Turns_No_Fringing']

## One_Turn_ER_No_Fringing

FEM reference at freqs: [1, 10000, 100000, 1000000]

| freq [Hz] | FEM [W] |
|---|---|
| 1 | 58.429 |
| 10000 | 65.320 |
| 100000 | 113.316 |
| 1000000 | 348.341 |

**Top 10 PyOM combinations (by mean |log-ratio| vs FEM):**

| rank | skin | prox | field | fringing | score | P@1 [W] | P@10000 [W] | P@100000 [W] | P@1000000 [W] |
|---|---|---|---|---|---|---|---|---|---|
| 1 | Ferreira | Lammeraner | BinnsLawrenson | Roshen | 0.104 | 68.55 | 68.60 | 0.00 | 0.00 |
| 2 | Ferreira | Lammeraner | Lammeraner | Roshen | 0.104 | 68.55 | 68.60 | 0.00 | 0.00 |
| 3 | Ferreira | Lammeraner | Wang | Roshen | 0.104 | 68.55 | 68.60 | 0.00 | 0.00 |
| 4 | Ferreira | Lammeraner | Albach | Roshen | 0.104 | 68.55 | 68.60 | 0.00 | 0.00 |
| 5 | Ferreira | Lammeraner | BinnsLawrenson | Albach | 0.104 | 68.55 | 68.60 | 0.00 | 0.00 |
| 6 | Ferreira | Lammeraner | Lammeraner | Albach | 0.104 | 68.55 | 68.60 | 0.00 | 0.00 |
| 7 | Ferreira | Lammeraner | Wang | Albach | 0.104 | 68.55 | 68.60 | 0.00 | 0.00 |
| 8 | Ferreira | Lammeraner | Albach | Albach | 0.104 | 68.55 | 68.60 | 0.00 | 0.00 |
| 9 | Dowell | Vandelac | BinnsLawrenson | Albach | 0.152 | 45.96 | 47.34 | 109.79 | 353.29 |
| 10 | Perry | Vandelac | BinnsLawrenson | Albach | 0.152 | 45.96 | 47.34 | 109.79 | 353.29 |

**PyOM default** (`Dowell/Ferreira/Albach/Roshen`): score=0.154  — 45.70 | 47.07 | 108.84 | 349.09

## One_Turn_Fringing

FEM reference at freqs: [1, 10000, 100000, 1000000]

| freq [Hz] | FEM [W] |
|---|---|
| 1 | 91.507 |
| 10000 | 206.187 |
| 100000 | 430.124 |
| 1000000 | 1283.689 |

**Top 10 PyOM combinations (by mean |log-ratio| vs FEM):**

| rank | skin | prox | field | fringing | score | P@1 [W] | P@10000 [W] | P@100000 [W] | P@1000000 [W] |
|---|---|---|---|---|---|---|---|---|---|
| 1 | Lotfi | Lammeraner | Lammeraner | Albach | 0.020 | 93.49 | 209.89 | 0.00 | 0.00 |
| 2 | Lotfi | Lammeraner | Wang | Albach | 0.020 | 93.49 | 209.89 | 0.00 | 0.00 |
| 3 | Lotfi | Lammeraner | Albach | Albach | 0.020 | 93.49 | 209.89 | 0.00 | 0.00 |
| 4 | Albach | Lammeraner | Lammeraner | Albach | 0.020 | 93.49 | 209.89 | 0.00 | 0.00 |
| 5 | Albach | Lammeraner | Wang | Albach | 0.020 | 93.49 | 209.89 | 0.00 | 0.00 |
| 6 | Albach | Lammeraner | Albach | Albach | 0.020 | 93.49 | 209.89 | 0.00 | 0.00 |
| 7 | Wojda | Lammeraner | Lammeraner | Albach | 0.020 | 93.49 | 209.89 | 0.00 | 0.00 |
| 8 | Wojda | Lammeraner | Wang | Albach | 0.020 | 93.49 | 209.89 | 0.00 | 0.00 |
| 9 | Wojda | Lammeraner | Albach | Albach | 0.020 | 93.49 | 209.89 | 0.00 | 0.00 |
| 10 | XiNan | Lammeraner | Lammeraner | Albach | 0.020 | 93.49 | 209.89 | 0.00 | 0.00 |

**PyOM default** (`Dowell/Ferreira/Albach/Roshen`): score=0.670  — 93.49 | 93.78 | 120.98 | 703.05

## Sixteen_Turns_Fringing_Close

FEM reference at freqs: [1, 10000, 100000, 1000000]

| freq [Hz] | FEM [W] |
|---|---|
| 1 | 7.401 |
| 10000 | 86.625 |
| 100000 | 307.949 |
| 1000000 | 1622.951 |

**Top 10 PyOM combinations (by mean |log-ratio| vs FEM):**

| rank | skin | prox | field | fringing | score | P@1 [W] | P@10000 [W] | P@100000 [W] | P@1000000 [W] |
|---|---|---|---|---|---|---|---|---|---|
| 1 | Kutkut | Ferreira | Lammeraner | Roshen | 1.851 | 7.67 | 46.73 | 3744.00 | 114068.92 |
| 2 | Kutkut | Ferreira | Wang | Roshen | 1.852 | 7.67 | 46.85 | 3755.58 | 114422.84 |
| 3 | Kutkut | Ferreira | Albach | Roshen | 1.852 | 7.67 | 46.85 | 3755.58 | 114422.84 |
| 4 | Kutkut | Ferreira | BinnsLawrenson | Roshen | 1.852 | 7.67 | 46.87 | 3756.94 | 114464.50 |
| 5 | Payne | Ferreira | Lammeraner | Roshen | 1.853 | 7.68 | 46.38 | 3741.63 | 114068.21 |
| 6 | Payne | Ferreira | Wang | Roshen | 1.854 | 7.68 | 46.50 | 3753.21 | 114422.12 |
| 7 | Payne | Ferreira | Albach | Roshen | 1.854 | 7.68 | 46.50 | 3753.21 | 114422.12 |
| 8 | Payne | Ferreira | BinnsLawrenson | Roshen | 1.854 | 7.68 | 46.52 | 3754.58 | 114463.79 |
| 9 | Albach | Ferreira | Lammeraner | Roshen | 1.855 | 7.67 | 45.88 | 3739.13 | 114053.97 |
| 10 | Wojda | Ferreira | Lammeraner | Roshen | 1.855 | 7.67 | 45.88 | 3739.15 | 114055.66 |

**PyOM default** (`Dowell/Ferreira/Albach/Roshen`): score=1.856  — 7.67 | 46.01 | 3751.11 | 114421.12

## Sixteen_Turns_Fringing_Far

FEM reference at freqs: [1, 10000, 100000, 1000000]

| freq [Hz] | FEM [W] |
|---|---|
| 1 | 7.628 |
| 10000 | 63.870 |
| 100000 | 207.511 |
| 1000000 | 1069.895 |

**Top 10 PyOM combinations (by mean |log-ratio| vs FEM):**

| rank | skin | prox | field | fringing | score | P@1 [W] | P@10000 [W] | P@100000 [W] | P@1000000 [W] |
|---|---|---|---|---|---|---|---|---|---|
| 1 | Lotfi | Lammeraner | Lammeraner | Roshen | 1.178 | 8.03 | 69.80 | 6184.25 | 0.00 |
| 2 | Albach | Lammeraner | Lammeraner | Roshen | 1.178 | 8.03 | 69.80 | 6184.26 | 0.00 |
| 3 | Wojda | Lammeraner | Lammeraner | Roshen | 1.178 | 8.03 | 69.80 | 6184.28 | 0.00 |
| 4 | XiNan | Lammeraner | Lammeraner | Roshen | 1.178 | 8.03 | 69.80 | 6184.28 | 0.00 |
| 5 | Dowell | Lammeraner | Lammeraner | Roshen | 1.178 | 8.03 | 69.80 | 6184.68 | 0.00 |
| 6 | Perry | Lammeraner | Lammeraner | Roshen | 1.178 | 8.03 | 69.80 | 6184.68 | 0.00 |
| 7 | Kazimierczuk | Lammeraner | Lammeraner | Roshen | 1.178 | 8.03 | 69.80 | 6184.68 | 0.00 |
| 8 | Dimitrakakis | Lammeraner | Lammeraner | Roshen | 1.178 | 8.03 | 69.80 | 6184.68 | 0.00 |
| 9 | Holguin | Lammeraner | Lammeraner | Roshen | 1.178 | 8.03 | 69.80 | 6184.68 | 0.00 |
| 10 | Payne | Lammeraner | Lammeraner | Roshen | 1.181 | 8.04 | 70.32 | 6186.88 | 0.00 |

**PyOM default** (`Dowell/Ferreira/Albach/Roshen`): score=1.476  — 8.03 | 16.20 | 805.24 | 24374.83

## Sixteen_Turns_Interleaving

FEM reference at freqs: [1, 10000, 100000, 1000000]

| freq [Hz] | FEM [W] |
|---|---|
| 1 | 14.824 |
| 10000 | 22.286 |
| 100000 | 53.628 |
| 1000000 | 643.632 |

**Top 10 PyOM combinations (by mean |log-ratio| vs FEM):**

| rank | skin | prox | field | fringing | score | P@1 [W] | P@10000 [W] | P@100000 [W] | P@1000000 [W] |
|---|---|---|---|---|---|---|---|---|---|
| 1 | Muehlethaler | Lammeraner | Wang | Albach | 0.231 | 17.11 | 17.34 | 39.76 | 0.00 |
| 2 | Muehlethaler | Lammeraner | Albach | Albach | 0.231 | 17.11 | 17.34 | 39.76 | 0.00 |
| 3 | Muehlethaler | Lammeraner | Wang | Roshen | 0.242 | 17.11 | 17.33 | 38.53 | 0.00 |
| 4 | Muehlethaler | Lammeraner | Albach | Roshen | 0.242 | 17.11 | 17.33 | 38.53 | 0.00 |
| 5 | Albach | Lammeraner | Wang | Albach | 0.360 | 31.06 | 31.28 | 53.69 | 0.00 |
| 6 | Albach | Lammeraner | Albach | Albach | 0.360 | 31.06 | 31.28 | 53.69 | 0.00 |
| 7 | Muehlethaler | Lammeraner | BinnsLawrenson | Albach | 0.360 | 17.11 | 17.22 | 27.21 | 0.00 |
| 8 | Albach | Lammeraner | Wang | Roshen | 0.367 | 31.06 | 31.27 | 52.46 | 0.00 |
| 9 | Albach | Lammeraner | Albach | Roshen | 0.367 | 31.06 | 31.27 | 52.46 | 0.00 |
| 10 | Muehlethaler | Lammeraner | BinnsLawrenson | Roshen | 0.374 | 17.11 | 17.20 | 26.09 | 0.00 |

**PyOM default** (`Dowell/Ferreira/Albach/Roshen`): score=1.043  — 56.79 | 56.81 | 58.28 | 105.15

## Sixteen_Turns_No_Fringing

FEM reference at freqs: [1, 10000, 100000, 1000000]

| freq [Hz] | FEM [W] |
|---|---|
| 1 | 5.638 |
| 10000 | 12.679 |
| 100000 | 46.219 |
| 1000000 | 566.152 |

**Top 10 PyOM combinations (by mean |log-ratio| vs FEM):**

| rank | skin | prox | field | fringing | score | P@1 [W] | P@10000 [W] | P@100000 [W] | P@1000000 [W] |
|---|---|---|---|---|---|---|---|---|---|
| 1 | Kutkut | Lammeraner | Lammeraner | Albach | 0.332 | 5.84 | 6.77 | 0.00 | 0.00 |
| 2 | Kutkut | Lammeraner | Lammeraner | Roshen | 0.332 | 5.84 | 6.77 | 0.00 | 0.00 |
| 3 | Kutkut | Lammeraner | BinnsLawrenson | Albach | 0.334 | 5.84 | 6.74 | 0.00 | 0.00 |
| 4 | Kutkut | Lammeraner | BinnsLawrenson | Roshen | 0.334 | 5.84 | 6.74 | 0.00 | 0.00 |
| 5 | Payne | Lammeraner | Lammeraner | Albach | 0.366 | 5.85 | 6.32 | 0.00 | 0.00 |
| 6 | Payne | Lammeraner | Lammeraner | Roshen | 0.366 | 5.85 | 6.32 | 0.00 | 0.00 |
| 7 | Payne | Lammeraner | BinnsLawrenson | Albach | 0.369 | 5.85 | 6.29 | 0.00 | 0.00 |
| 8 | Payne | Lammeraner | BinnsLawrenson | Roshen | 0.369 | 5.85 | 6.29 | 0.00 | 0.00 |
| 9 | Dowell | Lammeraner | Lammeraner | Albach | 0.402 | 5.84 | 5.88 | 0.00 | 0.00 |
| 10 | Perry | Lammeraner | Lammeraner | Albach | 0.402 | 5.84 | 5.88 | 0.00 | 0.00 |

**PyOM default** (`Dowell/Ferreira/Albach/Roshen`): score=1.023  — 5.84 | 8.04 | 216.50 | 4431.55

