Introduction

For our final project, we replicate the core findings of the paper, “The High-Dimensional Asymp-
totics of Principal Component Regression” by Alden Green and Elad Romanov. This paper inves-
tigates how Principal Component Analysis (PCA) combined with least squares regression, known
as Principal Component Regression (PCR), behaves in high-dimensional settings. Our goal is to
replicate the setup from the paper and to look at the optimal number of principal components to
use in PCR. We also explore how PCR performs when three key parameters are varied: τ1, which
controls the dominance of the first principal component, λ, which adjusts how strongly the true
coefficient vector aligns with that component, and p, the number of predictors in the data. We also
compare the performance of PCR with Ridge and Lasso.

Conclusion

We were able to replicate the main point of the paper: although the true β is only aligned with the
first principal direction, we needed to use more principal components in our regression to minimize
the estimation error. In addition, we looked at what happens when we vary τ1, λ, and p. We also
saw that Lasso consistently performed better than Ridge and PCR. This is because Lasso’s sparsity
assumption works very well within our framework, in which we assumed that the true β is only
aligned with the first principal direction.
Future work could explore the cases in which PCR outperforms Ridge, as we believe it should.
Since Ridge always fits all the predictors in the regression, PCR should occasionally outperform
Ridge using our framework. Lastly, future work could study a slightly different framework with a
more diffusive true β, where Lasso would perform worse.
