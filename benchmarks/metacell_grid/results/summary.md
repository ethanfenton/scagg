# Grid benchmark: full results

Mean over 10 simulated datasets per setting (4 control vs 4 treated donors). Power = share of true DE genes found at a matched 5 % observed FDR (genes ranked by p, cut where the true false discovery proportion first passes 5 %).

## Same genes in every responding cell: power at 5 % FDR

|               |   Similarity, 10 cells |   Similarity, 20 cells |   Random, 10 cells |   Random, 20 cells |   Pseudobulk |
|:--------------|-----------------------:|-----------------------:|-------------------:|-------------------:|-------------:|
| small, 10 %   |                  0.001 |                  0.001 |              0.001 |              0     |        0.001 |
| small, 20 %   |                  0.002 |                  0.001 |              0.001 |              0     |        0.001 |
| small, 30 %   |                  0.007 |                  0.005 |              0.003 |              0.004 |        0.006 |
| small, 50 %   |                  0.04  |                  0.032 |              0.025 |              0.024 |        0.033 |
| small, 100 %  |                  0.351 |                  0.382 |              0.359 |              0.358 |        0.432 |
| medium, 10 %  |                  0.002 |                  0.003 |              0.006 |              0.005 |        0.003 |
| medium, 20 %  |                  0.299 |                  0.335 |              0.075 |              0.065 |        0.066 |
| medium, 30 %  |                  0.475 |                  0.545 |              0.142 |              0.148 |        0.155 |
| medium, 50 %  |                  0.584 |                  0.643 |              0.374 |              0.371 |        0.385 |
| medium, 100 % |                  0.857 |                  0.868 |              0.835 |              0.868 |        0.894 |
| large, 10 %   |                  0.008 |                  0.007 |              0.116 |              0.112 |        0.096 |
| large, 20 %   |                  0.641 |                  0.674 |              0.347 |              0.346 |        0.336 |
| large, 30 %   |                  0.728 |                  0.804 |              0.43  |              0.412 |        0.416 |
| large, 50 %   |                  0.779 |                  0.863 |              0.682 |              0.68  |        0.687 |
| large, 100 %  |                  0.982 |                  0.988 |              0.983 |              0.987 |        0.993 |

## Different genes in different cells, partly tied to cell state: power at 5 % FDR

|              |   Similarity, 10 cells |   Similarity, 20 cells |   Random, 10 cells |   Random, 20 cells |   Pseudobulk |
|:-------------|-----------------------:|-----------------------:|-------------------:|-------------------:|-------------:|
| small, 10 %  |                  0.001 |                  0.001 |              0.003 |              0.001 |        0.002 |
| small, 20 %  |                  0.002 |                  0.002 |              0.002 |              0.001 |        0.002 |
| small, 30 %  |                  0.008 |                  0.01  |              0.003 |              0.004 |        0.006 |
| small, 50 %  |                  0.029 |                  0.031 |              0.008 |              0.006 |        0.01  |
| medium, 10 % |                  0.018 |                  0.017 |              0.01  |              0.006 |        0.006 |
| medium, 20 % |                  0.241 |                  0.216 |              0.065 |              0.069 |        0.064 |
| medium, 30 % |                  0.407 |                  0.47  |              0.173 |              0.181 |        0.165 |
| medium, 50 % |                  0.506 |                  0.562 |              0.26  |              0.257 |        0.257 |
| large, 10 %  |                  0.055 |                  0.043 |              0.186 |              0.156 |        0.124 |
| large, 20 %  |                  0.615 |                  0.606 |              0.337 |              0.339 |        0.32  |
| large, 30 %  |                  0.716 |                  0.74  |              0.423 |              0.424 |        0.419 |
| large, 50 %  |                  0.755 |                  0.824 |              0.552 |              0.528 |        0.535 |

## Different genes in different cells, unrelated to cell state: power at 5 % FDR

|              |   Similarity, 10 cells |   Similarity, 20 cells |   Random, 10 cells |   Random, 20 cells |   Pseudobulk |
|:-------------|-----------------------:|-----------------------:|-------------------:|-------------------:|-------------:|
| small, 10 %  |                  0.002 |                  0.001 |              0.002 |              0     |        0     |
| small, 20 %  |                  0.001 |                  0.002 |              0.001 |              0.001 |        0     |
| small, 30 %  |                  0.001 |                  0.005 |              0.004 |              0.003 |        0.004 |
| small, 50 %  |                  0.013 |                  0.015 |              0.018 |              0.022 |        0.013 |
| medium, 10 % |                  0.015 |                  0.012 |              0.011 |              0.004 |        0.003 |
| medium, 20 % |                  0.134 |                  0.132 |              0.056 |              0.041 |        0.034 |
| medium, 30 % |                  0.346 |                  0.36  |              0.186 |              0.176 |        0.173 |
| medium, 50 % |                  0.538 |                  0.559 |              0.37  |              0.369 |        0.39  |
| large, 10 %  |                  0.105 |                  0.073 |              0.18  |              0.172 |        0.102 |
| large, 20 %  |                  0.65  |                  0.663 |              0.329 |              0.338 |        0.319 |
| large, 30 %  |                  0.733 |                  0.773 |              0.436 |              0.437 |        0.431 |
| large, 50 %  |                  0.803 |                  0.865 |              0.707 |              0.689 |        0.697 |

## Observed FDR at BH 0.05

Settings where a method makes only a handful of calls give noisy values (one false call in ten = 0.1).

|                         |   Similarity, 10 cells |   Similarity, 20 cells |   Random, 10 cells |   Random, 20 cells |   Pseudobulk |
|:------------------------|-----------------------:|-----------------------:|-------------------:|-------------------:|-------------:|
| mod_rand, large, 10 %   |                  0.022 |                  0.019 |              0.029 |              0.012 |        0.015 |
| mod_rand, large, 20 %   |                  0.051 |                  0.05  |              0.046 |              0.038 |        0.043 |
| mod_rand, large, 30 %   |                  0.043 |                  0.053 |              0.042 |              0.045 |        0.049 |
| mod_rand, large, 50 %   |                  0.041 |                  0.053 |              0.033 |              0.032 |        0.043 |
| mod_rand, medium, 10 %  |                  0.1   |                  0.05  |              0.1   |              0.1   |        0.1   |
| mod_rand, medium, 20 %  |                  0.06  |                  0.049 |              0.106 |              0.12  |        0.101 |
| mod_rand, medium, 30 %  |                  0.042 |                  0.044 |              0.046 |              0.031 |        0.051 |
| mod_rand, medium, 50 %  |                  0.036 |                  0.038 |              0.041 |              0.031 |        0.035 |
| mod_rand, small, 10 %   |                  0     |                  0.1   |              0.1   |              0.1   |        0     |
| mod_rand, small, 20 %   |                  0     |                  0     |              0     |              0     |        0     |
| mod_rand, small, 30 %   |                  0.1   |                  0     |              0     |              0     |        0     |
| mod_rand, small, 50 %   |                  0     |                  0     |              0     |              0     |        0     |
| mod_state, large, 10 %  |                  0.03  |                  0.039 |              0.029 |              0.032 |        0.04  |
| mod_state, large, 20 %  |                  0.044 |                  0.044 |              0.048 |              0.044 |        0.039 |
| mod_state, large, 30 %  |                  0.037 |                  0.036 |              0.043 |              0.034 |        0.047 |
| mod_state, large, 50 %  |                  0.044 |                  0.037 |              0.041 |              0.031 |        0.042 |
| mod_state, medium, 10 % |                  0     |                  0     |              0     |              0     |        0     |
| mod_state, medium, 20 % |                  0.034 |                  0.028 |              0.045 |              0.034 |        0.049 |
| mod_state, medium, 30 % |                  0.035 |                  0.027 |              0.029 |              0.024 |        0.029 |
| mod_state, medium, 50 % |                  0.038 |                  0.037 |              0.032 |              0.035 |        0.039 |
| mod_state, small, 10 %  |                  0     |                  0     |              0     |              0     |        0     |
| mod_state, small, 20 %  |                  0     |                  0.1   |              0     |              0     |        0.1   |
| mod_state, small, 30 %  |                  0     |                  0     |              0     |              0     |        0     |
| mod_state, small, 50 %  |                  0     |                  0     |              0     |              0     |        0     |
| shared, large, 10 %     |                  0.097 |                  0.133 |              0.052 |              0.055 |        0.057 |
| shared, large, 20 %     |                  0.048 |                  0.055 |              0.044 |              0.035 |        0.05  |
| shared, large, 30 %     |                  0.038 |                  0.046 |              0.031 |              0.036 |        0.041 |
| shared, large, 50 %     |                  0.038 |                  0.049 |              0.032 |              0.03  |        0.037 |
| shared, large, 100 %    |                  0.043 |                  0.037 |              0.036 |              0.031 |        0.044 |
| shared, medium, 10 %    |                  0.2   |                  0.067 |              0     |              0.2   |        0.2   |
| shared, medium, 20 %    |                  0.03  |                  0.036 |              0     |              0     |        0     |
| shared, medium, 30 %    |                  0.034 |                  0.038 |              0.038 |              0.033 |        0.037 |
| shared, medium, 50 %    |                  0.043 |                  0.038 |              0.049 |              0.044 |        0.056 |
| shared, medium, 100 %   |                  0.038 |                  0.035 |              0.039 |              0.035 |        0.05  |
| shared, small, 10 %     |                  0     |                  0     |              0     |              0     |        0     |
| shared, small, 20 %     |                  0.1   |                  0     |              0     |              0     |        0     |
| shared, small, 30 %     |                  0     |                  0     |              0     |              0     |        0     |
| shared, small, 50 %     |                  0.05  |                  0     |              0     |              0     |        0     |
| shared, small, 100 %    |                  0.039 |                  0.037 |              0.043 |              0.037 |        0.047 |

## Null (no true DE): share of genes with p < 0.05 (target 5 %)

| method               |   fpr05 |
|:---------------------|--------:|
| Similarity, 10 cells |   0.036 |
| Similarity, 20 cells |   0.038 |
| Random, 10 cells     |   0.035 |
| Random, 20 cells     |   0.037 |
| Pseudobulk           |   0.051 |
