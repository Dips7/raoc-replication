# OECD G7 results (oecd_20261204b)

Primary setting: mature = 4 quarters / 12 months after first release, constant γ = 0.02, α* = 0.10. Baselines available: first-release ACI, delayed ACI, ex-post oracle (Kuang/AgACI/SAOCP/PID pending).

## H2 (primary): excess final miscoverage after the 2020 shock (first 8 quarters / 24 months)

| unit    |   ACI first release |   Delayed ACI (mature) |   RA-ACI |   Oracle (ex post) |   Delayed − RA |
|:--------|--------------------:|-----------------------:|---------:|-------------------:|---------------:|
| gdp_CAN |               0.4   |                  0.9   |    0.4   |              0.4   |          0.5   |
| gdp_DEU |               0.275 |                  0.4   |    0.275 |              0.275 |          0.125 |
| gdp_FRA |               0.525 |                  0.775 |    0.4   |              0.4   |          0.375 |
| gdp_GBR |               0.65  |                  0.775 |    0.65  |              0.65  |          0.125 |
| gdp_ITA |               0.4   |                  0.65  |    0.4   |              0.4   |          0.25  |
| gdp_JPN |               0.275 |                  0.15  |    0.15  |              0.15  |          0     |
| gdp_USA |               0.4   |                  0.65  |    0.525 |              0.525 |          0.125 |
| ip_CAN  |               0.192 |                  0.358 |    0.15  |              0.15  |          0.208 |
| ip_DEU  |               0.108 |                  0.317 |    0.233 |              0.192 |          0.083 |
| ip_FRA  |               0.108 |                  0.358 |    0.108 |              0.15  |          0.25  |
| ip_GBR  |               0.15  |                  0.358 |    0.15  |              0.15  |          0.208 |
| ip_ITA  |               0.317 |                  0.442 |    0.233 |              0.192 |          0.208 |
| ip_JPN  |               0.15  |                  0.317 |    0.233 |              0.233 |          0.083 |
| ip_USA  |               0.233 |                  0.525 |    0.275 |              0.233 |          0.25  |

RA-ACI lower in **13 of 13** units (ties excluded); one-sided sign test p = 0.0001. Mean difference 0.199 (unit bootstrap 95% CI 0.140 to 0.268; one-sided lower bound 0.146). Pre-registered criterion (p < 0.05 and CI excluding 0): **SUPPORTED**.

## H1: direction of first-release ACI's final-vintage gap vs Mankiw–Shapiro label

| unit    | label   |   t_R_on_Y1 |   t_R_on_YK |   first_release_cov |   final_cov |   net_crossing | predicted   | observed   |
|:--------|:--------|------------:|------------:|--------------------:|------------:|---------------:|:------------|:-----------|
| gdp_CAN | news    |      -0.225 |       2.52  |               0.897 |       0.897 |          0     | under       | under      |
| gdp_DEU | news    |      -0.51  |       2.158 |               0.926 |       0.926 |          0     | under       | over       |
| gdp_FRA | news    |       0.796 |       4.487 |               0.897 |       0.882 |          0.015 | under       | under      |
| gdp_GBR | news    |      -0.539 |       2.713 |               0.882 |       0.882 |          0     | under       | under      |
| gdp_ITA | noise   |      -1.124 |       1.021 |               0.882 |       0.882 |          0     | over        | under      |
| gdp_JPN | news    |      -0.635 |       2.556 |               0.882 |       0.868 |          0.015 | under       | under      |
| gdp_USA | news    |       0.744 |       3.144 |               0.897 |       0.882 |          0.015 | under       | under      |
| ip_CAN  | news    |      -0.754 |       3.847 |               0.916 |       0.891 |          0.025 | under       | under      |
| ip_DEU  | noise   |     -13.858 |      -5.53  |               0.916 |       0.946 |         -0.03  | over        | over       |
| ip_FRA  | news    |      -2.862 |       3.237 |               0.916 |       0.926 |         -0.01  | under       | over       |
| ip_GBR  | news    |      -0.884 |       4.393 |               0.901 |       0.906 |         -0.005 | under       | over       |
| ip_ITA  | noise   |      -3.778 |       3.345 |               0.901 |       0.881 |          0.02  | over        | under      |
| ip_JPN  | noise   |      -7.844 |      -0.32  |               0.896 |       0.916 |         -0.02  | over        | over       |
| ip_USA  | noise   |      -2.169 |       1.58  |               0.921 |       0.926 |         -0.005 | over        | over       |

Predicted direction matched in **9 of 14** series; one-sided binomial p = 0.2120.

## H3: interval score vs mature value, delayed ACI − RA-ACI (positive favours RA-ACI)

| unit    |   mean_IS_delayed |   mean_IS_ra |   mean_diff |   dm_z |   p_two_sided |   n |   nw_lag |   p_holm |
|:--------|------------------:|-------------:|------------:|-------:|--------------:|----:|---------:|---------:|
| gdp_CAN |            58.213 |       40.818 |      17.395 |  2.345 |         0.019 |  68 |        3 |    0.151 |
| gdp_DEU |            71.058 |       58.999 |      12.058 |  1.637 |         0.102 |  68 |        3 |    0.407 |
| gdp_FRA |            98.529 |       75.37  |      23.16  |  2.349 |         0.019 |  68 |        3 |    0.151 |
| gdp_GBR |           112.965 |       99.065 |      13.9   |  2.336 |         0.019 |  68 |        3 |    0.151 |
| gdp_ITA |            97.895 |      102.723 |      -4.828 | -0.847 |         0.397 |  68 |        3 |    0.616 |
| gdp_JPN |            45.898 |       48.497 |      -2.599 | -1.02  |         0.308 |  68 |        3 |    0.616 |
| gdp_USA |            41.243 |       36.095 |       5.149 |  1.275 |         0.202 |  68 |        3 |    0.607 |
| ip_CAN  |            13.142 |        7.472 |       5.669 |  3.716 |         0     | 202 |        4 |    0.002 |
| ip_DEU  |            28.721 |       18.18  |      10.541 |  4.149 |         0     | 202 |        4 |    0     |
| ip_FRA  |            22.188 |       14.168 |       8.02  |  2.957 |         0.003 | 202 |        4 |    0.028 |
| ip_GBR  |            17.872 |       10.677 |       7.195 |  3.096 |         0.002 | 202 |        4 |    0.02  |
| ip_ITA  |            38.247 |       30.053 |       8.193 |  2.065 |         0.039 | 202 |        4 |    0.195 |
| ip_JPN  |            27.439 |       20.996 |       6.443 |  4.001 |         0     | 202 |        4 |    0.001 |
| ip_USA  |            14.52  |        7.774 |       6.746 |  4.658 |         0     | 202 |        4 |    0     |

RA-ACI lower mean score in 12 of 14 series; median per-series difference 7.607. Significant after Holm (5%): RA better in 6, worse in 0.

## Coverage and interval diagnostics (primary setting, mean over series)

|                          |   final_coverage |   first_coverage |   whole_line_share |   median_width |   mean_interval_score |   ep_recovery |
|:-------------------------|-----------------:|-----------------:|-------------------:|---------------:|----------------------:|--------------:|
| ('gdp', 'aci_first')     |            0.889 |            0.895 |              0.025 |         16.579 |                64.403 |         3.286 |
| ('gdp', 'aci_mature')    |            0.859 |            0.857 |              0.235 |         17.253 |                75.115 |         5.429 |
| ('gdp', 'oracle')        |            0.901 |            0.903 |              0.034 |         17.194 |                66.479 |         3.143 |
| ('gdp', 'ra_aci')        |            0.899 |            0.899 |              0.048 |         17.553 |                65.938 |         3.143 |
| ('gdp', 'ra_aci_buffer') |            0.895 |            0.899 |              0.05  |         18.448 |                68.65  |         3.143 |
| ('gdp', 'ra_aci_regime') |            0.891 |            0.895 |              0.011 |         16.982 |                64.2   |         3.143 |
| ('ip', 'aci_first')      |            0.913 |            0.909 |              0.056 |          5.647 |                16.05  |         7.429 |
| ('ip', 'aci_mature')     |            0.884 |            0.885 |              0.366 |          5.018 |                23.161 |        14     |
| ('ip', 'oracle')         |            0.908 |            0.896 |              0.058 |          5.156 |                15.558 |         7.429 |
| ('ip', 'ra_aci')         |            0.909 |            0.899 |              0.075 |          5.294 |                15.617 |         7.571 |
| ('ip', 'ra_aci_buffer')  |            0.907 |            0.895 |              0.068 |          5.119 |                16.458 |         8.143 |
| ('ip', 'ra_aci_regime')  |            0.902 |            0.895 |              0.071 |          5.097 |                15.864 |         8     |

## Final-vintage coverage by series (primary setting)

| unit    |   ACI first release |   Delayed ACI (mature) |   RA-ACI |   Oracle (ex post) |   RA-ACI + buffer |   RA-ACI regime |
|:--------|--------------------:|-----------------------:|---------:|-------------------:|------------------:|----------------:|
| gdp_CAN |               0.897 |                  0.824 |    0.897 |              0.897 |             0.882 |           0.882 |
| gdp_DEU |               0.926 |                  0.882 |    0.926 |              0.926 |             0.926 |           0.912 |
| gdp_FRA |               0.882 |                  0.853 |    0.912 |              0.912 |             0.912 |           0.897 |
| gdp_GBR |               0.882 |                  0.838 |    0.882 |              0.882 |             0.868 |           0.897 |
| gdp_ITA |               0.882 |                  0.853 |    0.897 |              0.897 |             0.897 |           0.868 |
| gdp_JPN |               0.868 |                  0.897 |    0.897 |              0.897 |             0.897 |           0.882 |
| gdp_USA |               0.882 |                  0.868 |    0.882 |              0.897 |             0.882 |           0.897 |
| ip_CAN  |               0.891 |                  0.871 |    0.901 |              0.906 |             0.901 |           0.891 |
| ip_DEU  |               0.946 |                  0.891 |    0.911 |              0.916 |             0.911 |           0.891 |
| ip_FRA  |               0.926 |                  0.916 |    0.931 |              0.921 |             0.926 |           0.926 |
| ip_GBR  |               0.906 |                  0.886 |    0.906 |              0.901 |             0.906 |           0.901 |
| ip_ITA  |               0.881 |                  0.881 |    0.911 |              0.906 |             0.901 |           0.891 |
| ip_JPN  |               0.916 |                  0.871 |    0.886 |              0.886 |             0.886 |           0.891 |
| ip_USA  |               0.926 |                  0.871 |    0.921 |              0.921 |             0.921 |           0.921 |

## Sensitivity: H2 mean difference and final coverage by setting

| span    | step       |   alpha | ra_lower   |   mean_diff |   cov_ra |   cov_delayed |   cov_first |   nominal |
|:--------|:-----------|--------:|:-----------|------------:|---------:|--------------:|------------:|----------:|
| long    | const_0.02 |     0.1 | 8/14       |       0.06  |    0.895 |         0.862 |       0.893 |       0.9 |
| primary | const_0.01 |     0.1 | 12/14      |       0.158 |    0.9   |         0.872 |       0.895 |       0.9 |
| primary | const_0.01 |     0.2 | 8/14       |       0.062 |    0.795 |         0.782 |       0.797 |       0.8 |
| primary | const_0.02 |     0.1 | 13/14      |       0.199 |    0.904 |         0.872 |       0.901 |       0.9 |
| primary | const_0.02 |     0.2 | 10/14      |       0.092 |    0.795 |         0.784 |       0.791 |       0.8 |
| primary | const_0.05 |     0.1 | 12/14      |       0.205 |    0.908 |         0.88  |       0.904 |       0.9 |
| primary | const_0.05 |     0.2 | 12/14      |       0.182 |    0.802 |         0.785 |       0.793 |       0.8 |
| primary | decay_0.05 |     0.1 | 9/14       |       0.071 |    0.91  |         0.896 |       0.909 |       0.9 |
| primary | decay_0.05 |     0.2 | 11/14      |       0.119 |    0.8   |         0.789 |       0.797 |       0.8 |