# pairedAlloc

`pairedAlloc` calculates exact McNemar power, minimum exclusive detection
yields, equal-cost exchange comparisons, and least-cost balanced allocations
for matched-pair experiments with optional secondary specimens.

## Installation

Install the development version from GitHub:

```r
# install.packages("remotes")
remotes::install_github("marllon25/pairedAlloc")
```

## Quick example

```r
library(pairedAlloc)

# Exact power for 30 pairs with 4 receiving both specimens
mix_power(n = 30, m = 4, p = 0.30, g = 0.20, k = 8)

# Least-cost balanced frontier up to 30 pairs
frontier(p = 0.30, g = 0.20, cap = 30)

# Minimum exclusive yield required at fixed capacity (20 pairs)
break_even(n = 20, m = 20, p = 0.44, k = 8, t = 0.80)
```
