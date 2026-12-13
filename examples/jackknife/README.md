# A ratio of correlated measurements

An equation-of-motion estimator of the self-energy involves a ratio $F/G$ of two quantities measured on the same configurations. The covariance can strongly reduce the uncertainty of the ratio even when both individual errors are large. The limiting case of perfect correlation provides a test of the pairing of the measurements.

## Paired jackknife samples

Each row represents an independent, equally weighted bin at one frequency. The two real measurements share a common fluctuating amplitude. For $B=4$ and $\theta=\overline F/\overline G$, the jackknife estimates are

$$
\theta_{(-j)}=\frac{\sum_{b\ne j}F_b}{\sum_{b\ne j}G_b},\qquad
s_\theta^2=\frac{B-1}{B}\sum_j
|\theta_{(-j)}-\overline{\theta_{(-)}}|^2 .
$$

The last bar averages the delete-one estimates. The reported central value uses the full means. Computing a ratio in every bin and then averaging is generally a different estimator.

## Expected results

The $G$ values are $1,2,3,4$. Their mean is $2.5$ and the sum of squared deviations is 5. The error of the mean is $\sqrt{5/[4(4-1)]}$. For the ratio, $F_b=2G_b$ survives **every** deletion.

| Error of mean $G$ | Ratio of means | Error of ratio |
|---:|---:|---:|
| 0.6454972244 | 2 | 0 |

![Reversing the second column changes the correlation but preserves both means. Only the original pairs give identical ratios after each deletion.](../../docs/figures/jackknife.png)

## A pairing test

Reversing the second column preserves each mean and its standard error. The ratio of means remains two, but the four ratios after deletion now differ because the joint distribution has changed. In a Monte Carlo calculation the bins must be long enough for successive rows to be approximately independent. Measurements from the same bin must remain paired across all frequencies.
