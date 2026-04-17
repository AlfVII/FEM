# FEM vs PyOM — 5 parameters × first 5 MAS examples

## 00_debug.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | 3.51 µH | 5.18 µH | 1.478× |
| L_leak | — | — | — |
| P_cu | 1.81 mW | 1.75 mW | 0.968× |
| P_core | 113 nW | 217 nW | 1.921× |
| C_stray | 0 | 3.41 pF | — |

## 01_simple_inductor_etd34_n87.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | 78.9 µH | 346 µH | 4.386× |
| L_leak | — | — | — |
| P_cu | 718 mW | 1.859 W | 2.588× |
| P_core | 61.7 mW | 30.2 kW | 489499.825× |
| C_stray | 0.0325 pF | 35.4 pF | 1089.085× |

## 01_simple_inductor_etd34_n87_1Hz.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | 78.9 µH | 264 µH | 3.340× |
| L_leak | — | — | — |
| P_cu | 247 mW | 158 mW | 0.637× |
| P_core | 1.51 nW | 266 µW | 176569.669× |
| C_stray | 0.0325 pF | 35.6 pF | 1093.318× |

## 02_flyback_efd25_3c95.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | 387 µH | — | — |
| L_leak | — | — | — |
| P_cu | 465 mW | — | — |
| P_core | 200 mW | — | — |
| C_stray | 0.269 pF | — | — |

## 03_buck_inductor_pq3230_n95.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | 19 µH | 65.6 µH | 3.452× |
| L_leak | — | — | — |
| P_cu | 1.167 W | 106.6 W | 91.302× |
| P_core | 36.6 mW | 3.92 kW | 106985.808× |
| C_stray | 3.29 pF | 2.31 nF | 702.630× |

## 04_forward_xfmr_e3216_n87.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | 716 µH | — | — |
| L_leak | — | — | — |
| P_cu | 750 mW | — | — |
| P_core | 109 mW | — | — |
| C_stray | 0.819 pF | — | — |

## 05_pfc_inductor_t4020_hf60.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | — | — | — |
| L_leak | — | — | — |
| P_cu | — | — | — |
| P_core | — | — | — |
| C_stray | — | — | — |

## 06_llc_xfmr_eq4128_3c97.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | — | — | — |
| L_leak | — | — | — |
| P_cu | — | — | — |
| P_core | — | — | — |
| C_stray | — | — | — |

## 07_cmc_t2515_w800.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | — | — | — |
| L_leak | — | — | — |
| P_cu | — | — | — |
| P_core | — | — | — |
| C_stray | — | — | — |

## 08_pq_inductor_pq5050_n27.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | 613 µH | 2.65 mH | 4.319× |
| L_leak | — | — | — |
| P_cu | 560 mW | 3.678 W | 6.565× |
| P_core | 83.3 mW | 2.19 kW | 26311.263× |
| C_stray | 0.0329 pF | 225 pF | 6836.106× |

## 09_planar_xfmr_er2510_3c94.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | 59.3 µH | 57.3 µH | 0.966× |
| L_leak | 205 nH | 221 nH | 1.077× |
| P_cu | 746 mW | 11.34 W | 15.198× |
| P_core | 5.42 W | 2.13 W | 0.393× |
| C_stray | 8.57 pF | 120 pF | 14.003× |

## 10_emi_filter_ep13_3f46.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | 121 µH | 188 µH | 1.545× |
| L_leak | — | — | — |
| P_cu | 26.7 mW | 200 mW | 7.497× |
| P_core | 2.56 mW | 1.51 kW | 590703.000× |
| C_stray | 0.00867 pF | 16.2 pF | 1862.532× |

## 11_pushpull_etd49_tp4a.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | 388 µH | 609 µH | 1.569× |
| L_leak | 905 pH | 115 µH | 126518.322× |
| P_cu | 1.199 W | 31.5 mW | 0.026× |
| P_core | 21.2 mW | 114.1 W | 5377.205× |
| C_stray | 1.42 pF | 173 pF | 121.932× |

## 12_boost_inductor_t5026_26.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | — | — | — |
| L_leak | — | — | — |
| P_cu | — | — | — |
| P_core | — | — | — |
| C_stray | — | — | — |

## 13_current_sense_er95_n87.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | — | — | — |
| L_leak | — | — | — |
| P_cu | — | — | — |
| P_core | — | — | — |
| C_stray | — | — | — |

## 14_dab_xfmr_pm8770_n97.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | 571 µH | 480 µH | 0.841× |
| L_leak | — | 64.5 µH | — |
| P_cu | 456 mW | 1.288 W | 2.826× |
| P_core | 1.471 W | 1.24 kW | 842.971× |
| C_stray | 0.482 pF | 1.17 nF | 2421.110× |

## 15_gan_inductor_e138_3f4.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | 1.11 µH | — | — |
| L_leak | — | — | — |
| P_cu | 212 mW | — | — |
| P_core | 162 µW | — | — |
| C_stray | 0.114 pF | — | — |

## 16_coupled_inductor_e2513_dmr95.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | 21.3 µH | — | — |
| L_leak | — | — | — |
| P_cu | 390 mW | — | — |
| P_core | 23.4 mW | — | — |
| C_stray | 0.18 pF | — | — |

## 17_cllc_xfmr_e5528_3c92a.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | 710 µH | — | — |
| L_leak | 5.29 µH | — | — |
| P_cu | 143 mW | — | — |
| P_core | 483 mW | — | — |
| C_stray | 58.9 pF | — | — |

## 18_stacked_inductor_e7033_n27.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | 668 µH | — | — |
| L_leak | — | — | — |
| P_cu | 6.973 W | — | — |
| P_core | 43.3 mW | — | — |
| C_stray | 16.8 pF | — | — |

## 19_multi_op_xfmr_etd3920_pc95.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | 1.57 mH | 1.19 mH | 0.758× |
| L_leak | — | 321 µH | — |
| P_cu | 4.86 mW | 1.73 mW | 0.356× |
| P_core | 693 µW | 0 | 0.000× |
| C_stray | 0.305 pF | 155 pF | 507.793× |

## 20_iso_buckboost_epc25_3c91.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | 63.8 µH | 827 µH | 12.959× |
| L_leak | — | 270 µH | — |
| P_cu | 142 mW | 628 mW | 4.412× |
| P_core | 1.31 mW | 249 W | 190125.988× |
| C_stray | 0.219 pF | 137 pF | 624.140× |

## 21_interleaved_flyback_etd39_n87.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | 379 µH | 1.26 mH | 3.323× |
| L_leak | — | 346 µH | — |
| P_cu | 549 mW | 1.878 W | 3.424× |
| P_core | 827 mW | 11.5 kW | 13899.147× |
| C_stray | 0.172 pF | 176 pF | 1024.661× |

## 22_margin_tape_forward_e4218_3c95.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | 3.46 mH | — | — |
| L_leak | — | — | — |
| P_cu | 236 mW | — | — |
| P_core | 11.4 mW | — | — |
| C_stray | 0.412 pF | — | — |

## 23_interleaved_llc_pq3530_n97.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | 400 µH | 970 µH | 2.425× |
| L_leak | — | 475 µH | — |
| P_cu | 309 mW | 3.912 W | 12.678× |
| P_core | 164 mW | 119.2 W | 725.691× |
| C_stray | 6.2 pF | 286 pF | 46.139× |

## 24_margin_interleaved_flyback_pq3230_3c94.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | 914 µH | 31.3 µH | 0.034× |
| L_leak | — | 22.2 µH | — |
| P_cu | 1.18 W | 110 mW | 0.093× |
| P_core | 64.4 mW | 7.753 W | 120.460× |
| C_stray | 0.687 pF | 167 pF | 243.410× |

