# FEM vs PyOM — 5 parameters × first 5 MAS examples

## 220kW_trafo.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | 345 µH | — | — |
| L_leak | 5.33 µH | — | — |
| P_cu | 1.36 kW | — | — |
| P_core | 36.32 W | — | — |
| C_stray | 88 pF | — | — |

## 220kW_trafo_diffreent_wire_diameter.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | 345 µH | — | — |
| L_leak | 4.92 µH | — | — |
| P_cu | 11.8 kW | — | — |
| P_core | 36.32 W | — | — |
| C_stray | 49.6 pF | — | — |

## EQ41_solo3khz.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | 29.2 µH | 39.7 µH | 1.362× |
| L_leak | — | — | — |
| P_cu | 1.251 W | 1.429 W | 1.143× |
| P_core | 1.193 W | 0 | 0.000× |
| C_stray | 3.68 pF | 22.3 pF | 6.050× |

## Error_inductance_with_Csv.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | 31.2 µH | 29.7 µH | 0.951× |
| L_leak | 5.2 µH | 462 nH | 0.089× |
| P_cu | 9.246 W | 25.62 W | 2.771× |
| P_core | 686 mW | 3.961 W | 5.771× |
| C_stray | 4.08 pF | 106 pF | 25.980× |

## LLC_trafo_first.json

| param | PyOM | FEM | FEM/PyOM |
|---|---|---|---|
| L_m | 1.16 mH | 1.16 mH | 1.001× |
| L_leak | 8.7 µH | 2.42 µH | 0.278× |
| P_cu | 14.88 W | 144.2 W | 9.691× |
| P_core | 4.066 W | 4.48 kW | 1102.742× |
| C_stray | 39.1 pF | 135 pF | 3.450× |

