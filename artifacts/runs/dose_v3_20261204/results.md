# Protocol v3 Study B results: semi-synthetic dose-response on FluView

Cells: 1100 (regions 11 x seeds 20 x s 5).

## H6: does the RA advantage grow with revision size s?

D1 = |cov_first - 0.90| - |cov_RA - 0.90| (validity gain over first release); D2 = delayed - RA episode excess (recovery gain). Permutation shuffles s within region x seed (10000 permutations, seed 20261204).

| measure   | role         |   spearman_rho |   perm_p_one_sided |    n | verdict   |
|:----------|:-------------|---------------:|-------------------:|-----:|:----------|
| D1_qt     | PRIMARY (H6) |         0.9531 |             0.0001 | 1100 | SUPPORTED |
| D2_qt     | secondary    |        -0.4821 |             1      | 1100 | -         |
| D1_aci    | secondary    |         0.9583 |             0.0001 | 1100 | -         |
| D2_aci    | secondary    |        -0.2948 |             1      | 1100 | -         |

## Final-vintage coverage by s (mean ± 95% CI over region x seed)

|    s | qt_first_asym   | qt_mature_asym   | ra_qt_asym    | qt_oracle_asym   | aci_first     | aci_mature    | ra_aci        | kuang_ot      |
|-----:|:----------------|:-----------------|:--------------|:-----------------|:--------------|:--------------|:--------------|:--------------|
| 0    | 0.900 ± 0.001   | 0.896 ± 0.000    | 0.899 ± 0.000 | 0.899 ± 0.000    | 0.904 ± 0.001 | 0.899 ± 0.001 | 0.902 ± 0.000 | 0.909 ± 0.002 |
| 0.1  | 0.865 ± 0.002   | 0.895 ± 0.001    | 0.897 ± 0.000 | 0.898 ± 0.000    | 0.839 ± 0.002 | 0.901 ± 0.001 | 0.903 ± 0.000 | 0.932 ± 0.002 |
| 0.2  | 0.784 ± 0.005   | 0.893 ± 0.001    | 0.895 ± 0.001 | 0.896 ± 0.001    | 0.744 ± 0.005 | 0.901 ± 0.001 | 0.903 ± 0.000 | 0.941 ± 0.002 |
| 0.35 | 0.675 ± 0.007   | 0.891 ± 0.001    | 0.893 ± 0.001 | 0.893 ± 0.001    | 0.637 ± 0.006 | 0.901 ± 0.001 | 0.901 ± 0.000 | 0.938 ± 0.002 |
| 0.5  | 0.604 ± 0.007   | 0.889 ± 0.001    | 0.892 ± 0.001 | 0.893 ± 0.001    | 0.579 ± 0.006 | 0.901 ± 0.001 | 0.901 ± 0.000 | 0.936 ± 0.002 |

## Theorem 3 check and gains by s

|    s |   ra_qt_absdev_max |   thm3_bound_total_min |   within_bound_share |   D1_qt_mean |   D2_qt_mean |   IS_ra_over_first |   IS_ra_over_delayed |
|-----:|-------------------:|-----------------------:|---------------------:|-------------:|-------------:|-------------------:|---------------------:|
| 0    |             0.0104 |                 0.0657 |                    1 |       0.0021 |       0.0084 |             1.0028 |               0.8524 |
| 0.1  |             0.012  |                 0.0705 |                    1 |       0.0317 |       0.0016 |             0.9296 |               0.9116 |
| 0.2  |             0.018  |                 0.0747 |                    1 |       0.1108 |      -0.0083 |             0.7477 |               0.9184 |
| 0.35 |             0.0241 |                 0.0758 |                    1 |       0.2186 |      -0.0198 |             0.5912 |               0.8977 |
| 0.5  |             0.0256 |                 0.0797 |                    1 |       0.2884 |      -0.021  |             0.5202 |               0.8836 |

## Runtime (seconds per call)

| method         |   count |   mean |   max |
|:---------------|--------:|-------:|------:|
| aci_first      |    1100 |  0.141 | 0.401 |
| aci_mature     |    1100 |  0.14  | 0.726 |
| forecaster     |    1100 |  0.665 | 1.702 |
| kuang_ot       |    1100 |  1.76  | 4.049 |
| oracle         |    1100 |  0.137 | 0.531 |
| qt_first_asym  |    1100 |  0.137 | 0.381 |
| qt_mature_asym |    1100 |  0.137 | 0.399 |
| qt_oracle_asym |    1100 |  0.142 | 0.448 |
| ra_aci         |    1100 |  0.149 | 0.544 |
| ra_qt_asym     |    1100 |  0.154 | 0.706 |