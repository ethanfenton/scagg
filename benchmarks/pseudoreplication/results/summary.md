Replicates: 16 null, 16 DE, 8 null with equal donor variance across genes. Genes tested per replicate: median 1963.

## Variance by unit type (null scenario, median over genes, mean over reps)

|                          |   units_per_sample |   within_var |   between_var |     icc |   dupcor_consensus |
|:-------------------------|-------------------:|-------------:|--------------:|--------:|-------------------:|
| single cells             |            326.500 |        0.898 |         0.021 |   0.022 |              0.033 |
| metacells 10, random     |             32.250 |        0.477 |         0.096 |   0.200 |              0.235 |
| metacells 20, random     |             16.000 |        0.220 |         0.110 |   0.341 |              0.374 |
| metacells 10, similarity |             32.250 |        0.572 |         0.091 |   0.171 |              0.214 |
| metacells 20, similarity |             16.000 |        0.292 |         0.104 |   0.284 |              0.333 |
| pseudobulk               |              1.000 |        0.000 |         0.151 | nan     |            nan     |

## Calibration (null) and power / FDR (10% DE genes), BH 0.05

|                                               |   fpr_p05 |   fpr_p01 |   mean_false_hits_bh05 |   reps_with_any_false_hit |   power_bh05 |   fdr_bh05 |   fpr_p05_equal_donor_var |
|:----------------------------------------------|----------:|----------:|-----------------------:|--------------------------:|-------------:|-----------:|--------------------------:|
| Wilcoxon, single cells                        |     0.517 |     0.418 |                911.062 |                     1.000 |        0.961 |      0.813 |                     0.506 |
| voom, metacells 10 (no block)                 |     0.476 |     0.370 |                806.375 |                     1.000 |        0.954 |      0.795 |                     0.469 |
| limma-trend + dupCor, single cells            |     0.119 |     0.069 |                 91.812 |                     1.000 |        0.636 |      0.467 |                     0.098 |
| voom + dupCor, metacells 10 random            |     0.128 |     0.072 |                 96.688 |                     1.000 |        0.662 |      0.464 |                     0.111 |
| voom + dupCor, metacells 20 random            |     0.126 |     0.070 |                 84.750 |                     1.000 |        0.663 |      0.451 |                     0.108 |
| voom + dupCor, metacells 10 similarity        |     0.140 |     0.082 |                113.562 |                     1.000 |        0.671 |      0.498 |                     0.123 |
| voom + dupCor, metacells 20 similarity        |     0.141 |     0.079 |                106.375 |                     1.000 |        0.679 |      0.481 |                     0.127 |
| voom + binned dupCor, metacells 10 random     |     0.104 |     0.050 |                 41.812 |                     1.000 |        0.745 |      0.319 |                     0.074 |
| voom + binned dupCor, metacells 10 similarity |     0.122 |     0.062 |                 62.750 |                     1.000 |        0.755 |      0.367 |                     0.091 |
| dream, metacells 10 random                    |     0.063 |     0.017 |                  1.812 |                     0.688 |        0.494 |      0.116 |                     0.067 |
| dream, metacells 10 similarity                |     0.061 |     0.016 |                  2.188 |                     0.875 |        0.491 |      0.129 |                     0.064 |
| edgeR QL, pseudobulk                          |     0.057 |     0.011 |                  0.000 |                     0.000 |        0.544 |      0.053 |                     0.055 |
| DESeq2, pseudobulk                            |     0.063 |     0.020 |                  3.812 |                     0.938 |        0.678 |      0.131 |                     0.059 |
| limma-voom, pseudobulk                        |     0.051 |     0.010 |                  0.000 |                     0.000 |        0.524 |      0.046 |                     0.052 |

## Median runtime per replicate (s)

|                     |   seconds |
|:--------------------|----------:|
| wilcoxon_sc         |       0.5 |
| R_limma_edger_dream |     454.8 |
| R_deseq2            |       6.2 |
| edger_pb            |       0.2 |
| voom_pb             |       0.1 |
| dupcor_sc           |     170.5 |
| dupcor_mc10_rand    |       8.6 |
| dream_mc10_rand     |     122.7 |
| dupcor_mc20_rand    |       5.4 |
| dupcor_mc10_sim     |       8.6 |
| dream_mc10_sim      |     120.2 |
| dupcor_mc20_sim     |       5.4 |
