# fastkcv: Fast Exact Cross-Validation for Global Kriging

The same results as 'gstat' krige.cv() to numerical precision, much
faster. Leave-one-out, k-fold and buffered leave-one-out
cross-validation for simple, ordinary and universal kriging with every
observation in the neighborhood (global kriging), computed from one
factorization of the covariance matrix instead of one kriging fit per
fold (Dubrule (1983)
[doi:10.1007/BF01033232](https://doi.org/10.1007/BF01033232) ;
Ginsbourger and Schärer (2024)
[doi:10.1080/10618600.2024.2353633](https://doi.org/10.1080/10618600.2024.2353633)
). Works with nugget effects, nested and anisotropic variogram models.
Includes random, spatial block and k-means fold builders, scores for
comparing models and fold designs, and cross-validation for many nugget
values at once.

## See also

Useful links:

- <https://n-c-taylor.github.io/fastkcv/>

- <https://github.com/n-c-taylor/fastkcv>

- Report bugs at <https://github.com/n-c-taylor/fastkcv/issues>

## Author

**Maintainer**: Nicholas Taylor <nicholasclevelandtaylor@gmail.com>

Authors:

- Nicholas Taylor <nicholasclevelandtaylor@gmail.com>
