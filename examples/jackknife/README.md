# A ratio of correlated measurements

An equation-of-motion estimate of the self-energy uses a ratio $F/G$ of two quantities measured on the same configurations. Large individual error bars can coexist with a very precise ratio. Here the correlation is perfect, so a calculation that loses the pairing is easy to detect.

## Delete one row, not one column

Run `python example.py` or compile `example.cpp`. Each row is an independent, equally weighted bin at one frequency. The real numbers stand for a common fluctuating amplitude. With $B=4$ and $\theta=\overline F/\overline G$, form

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

## A pairing test

Reverse just the second column. Neither individual mean nor its standard error changes. The ratio of means is still two, but the four ratios after deletion now differ. The resulting uncertainty describes a different joint measurement. In a Monte Carlo calculation block the raw series long enough to make successive rows approximately independent, and keep the same rows together at every frequency.
