# Stroebl et al. (2026) Tables D.2 / D.3 vs reproduction

Entry-test reference, free amplitude, no outlier removal, B = 1000 draws per bootstrap.

## Calendar point estimates (Table D.2)

| Case | theta0 pub | theta0 repro | theta1 pub | theta1 repro | theta2 pub | theta2 repro |
| --- | --- | --- | --- | --- | --- | --- |
| 1 (S1) | 4894 | 4460 | 0.840 | 0.832 | 0.580 | 0.595 |
| 2 (S1+S2a) | 3701 | 3097 | 0.800 | 0.773 | 0.610 | 0.606 |
| 3 (S1+S2b) | 3941 | 3727 | 0.820 | 0.796 | 0.580 | 0.582 |

## SD of theta0 by uncertainty method, and the OED gain

Published blockwise-bootstrap SDs: 103.6, 89.01, 63.78; gain (Case 3 / Case 2) = 0.717.

| Method | Case 1 | Case 2 | Case 3 | Case 3 / Case 2 |
| --- | --- | --- | --- | --- |
| fisher | 207.8 | 86.1 | 68.3 | 0.793 |
| sandwich | 170.7 | 218.5 | 115.1 | 0.527 |
| boot_within | 74.2 | 85.1 | 97.4 | 1.144 |
| boot_pooled | 4333.4 | 325.1 | 136.4 | 0.419 |
| boot_residual | 213.2 | 88.3 | 64.3 | 0.728 |
| wild | 167.2 | 213.7 | 111.4 | 0.521 |

Fisher relative SD of theta0 on S1 (paper: 4.46%): 4.66%

## Cycle point estimates (Table D.3)

Fitted exponents e are shown with 1/e in brackets; published values are as printed.

| Case | theta0 pub / repro | theta1 pub / repro (1/p1) | theta2 pub / e (1/e) | theta3 pub / e (1/e) | theta4 pub / e (1/e) | theta5 pub / repro | RMSE |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 (S1) | 1318 / 2896 | 0.940 / 0.958 | 19.05 / -0.0238 (-42.0) | -12.81 / -0.0888 (-11.3) | 2.07 / 0.096 (10.4) | 0.600 / 0.600 | 0.0100 |
| 2 (S1+S2a) | 1537 / 2822 | 1.230 / 0.989 | 9.55 / -0.0636 (-15.7) | -21.63 / -0.0814 (-12.3) | 2.50 / 0.091 (10.9) | 0.520 / 0.592 | 0.0091 |
| 3 (S1+S2b) | 1115 / 3266 | 0.870 / 0.876 | 14.10 / 0.0899 (11.1) | -284.60 / -0.0331 (-30.2) | 1.50 / 0.170 (5.9) | 0.510 / 0.568 | 0.0117 |

## Cycle: SD of the C-rate exponents by method

| Method | Cch: Case 1 | Case 2 | Case 3 | Cdch: Case 1 | Case 2 | Case 3 |
| --- | --- | --- | --- | --- | --- | --- |
| fisher | 0.0188 | 0.0136 | 0.0101 | 0.0134 | 0.0104 | 0.0084 |
| sandwich | 0.0724 | 0.0456 | 0.0325 | 0.0557 | 0.0446 | 0.0249 |
| boot_within | 0.0410 | 0.0258 | 0.0147 | 0.0392 | 0.0292 | 0.0150 |
| boot_pooled | 0.0982 | 0.0553 | 0.0356 | 0.0610 | 0.0473 | 0.0283 |
| boot_residual | 0.0189 | 0.0136 | 0.0104 | 0.0133 | 0.0104 | 0.0085 |
| wild | 0.0708 | 0.0448 | 0.0315 | 0.0560 | 0.0440 | 0.0254 |
