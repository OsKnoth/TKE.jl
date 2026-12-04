| run | u* [m/s] | <w'θ'>₀ [K m/s] | h [m] | jet [m/s] | z_jet [m] | θ(z₁) [K] | turning [°] | energy residual / heat input |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| original v2 (800 m, 5 m, CN, explicit surface) | 0.259 | -0.0099 | 165 | 9.76 | 162 | 263.19 | 33.3 | 2.8e-03 |
| v2 scheme, GABLS1 set-up (400 m, 6.25 m) | 0.262 | -0.0101 | 166 | 9.77 | 166 | 263.22 | 33.6 | 2.7e-03 |
| consistent, CN, explicit surface | 0.262 | -0.0101 | 166 | 9.77 | 166 | 263.21 | 33.6 | -2.0e-11 |
| consistent, BE, implicit surface (default) | 0.262 | -0.0101 | 166 | 9.77 | 166 | 263.21 | 33.8 | -8.9e-11 |
