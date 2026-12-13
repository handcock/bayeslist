<img src="man/Figures/bayeslist_hl.png" align="left" width="250" height="250" style="padding:30px;" alt="list items"/>

# The `bayeslist` package

`bayeslist` is an R package for Bayesian analysis of list experiments, also known as the item count technique (ICT).

In a standard list experiment, respondents are randomly assigned to one of two groups. The control group receives a list of non-sensitive items. The treatment group receives the same list with one sensitive item added. Respondents report only how many items apply to them. `bayeslist` uses these counts to estimate the prevalence of the sensitive item and can incorporate additional information from a second list or from external sources.

# Installation

Install the released package from [CRAN](https://cran.r-project.org/package=bayeslist). It is the official version (Lu and Traunmüller 2026).

```r
install.packages("bayeslist")
```

The examples below use the forked development version of Handcock, Jackson and Rendall (2026). You can install it from this repository with `pak`.

```r
# install.packages("pak")
pak::pak("handcock/bayeslist")
```

# Implementation

Load the package and the example data.

```r
library(bayeslist)
data("srilanka", package = "bayeslist")
```

`srilanka` contains data for 247 respondents from a list experiment on wartime sexual violence in Sri Lanka. The control list contains three items. The treatment list adds a fourth item asking whether the respondent was personally sexually assaulted. `sexassault` is the total number of items reported, and `treatment` is `1` if the respondent received the longer list and `0` otherwise.

Compare the distribution of reported counts across groups. If adding the sensitive item does not change responses to the other items and respondents answer it truthfully, the difference in mean counts estimates prevalence.

```r
with(srilanka, table(treatment, sexassault))
arm_means <- with(srilanka, tapply(sexassault, treatment, mean))
unname(arm_means["1"] - arm_means["0"])
```

```text
[1] 0.2873443
```

## Single-list example

The main fitting function is `bayesICT()`. Use `sexassault ~ 1` for an intercept-only model that estimates overall prevalence. Set `J = 3` for the three non-sensitive items.

### Saturated model

The saturated model fits the count distributions separately for the two groups and uses the difference in expected counts to estimate prevalence.

```r
fit_single <- bayesICT(
  sexassault ~ 1,
  data = srilanka, treat = "treatment", J = 3,
  type = "outcome", list_variable_model = "saturated",
  nsim = 2000, warmup = 1000, nchain = 4, seeds = 314131
)
```

Summarize the fitted model with a 95% credible interval.

```r
summary(fit_single, probs = c(0.025, 0.975))
```

```text
                                     mean se_mean      sd     2.5%    97.5%    n_eff    Rhat
Control items:(Intercept)        -1.00431 0.00272 0.20442 -1.40305 -0.61186 5659.847 0.99999
Sensitive item:(Intercept)       -0.27983 0.00235 0.17565 -0.62410  0.06275 5568.490 0.99920
Proportion affirm. on sensitive   0.28882 0.00133 0.09858  0.09906  0.47897 5507.176 1.00003
```

The summary excerpts show the credible interval endpoints in the `2.5%` and `97.5%` columns and the MCMC diagnostics in `n_eff` and `Rhat`.

Plot the posterior distribution of prevalence.

```r
plot(fit_single, only_prev = TRUE)
```

![Single-list saturated model posterior histogram for sensitive-item prevalence](man/Figures/srilanka-prevalence.png)

### Parsimonious model

Set `list_variable_model = "parsimonious"` to fit a shared ordered logistic model for the non-sensitive count in both groups. For respondents who receive the longer list, the model adds a binary sensitive-item response to that count. With `sexassault ~ 1`, the probability of that response is the overall prevalence.

```r
fit_parsimonious <- bayesICT(
  sexassault ~ 1,
  data = srilanka, treat = "treatment", J = 3,
  type = "outcome", list_variable_model = "parsimonious",
  nsim = 2000, warmup = 1000, nchain = 4, seeds = 314131
)

summary(fit_parsimonious, probs = c(0.025, 0.975))
```

```text
                                     mean se_mean      sd     2.5%    97.5%    n_eff    Rhat
Control items:(Intercept)        -0.86726 0.00373 0.17586 -1.22076 -0.52822 2224.010 0.99997
Sensitive item:(Intercept)       -1.65577 0.01869 0.67043 -3.33695 -0.77095 1287.091 1.00458
Proportion affirm. on sensitive   0.17697 0.00155 0.07174  0.03432  0.31627 2136.627 1.00119
```

## Double-list example

In a double-list experiment, each respondent answers two lists with different sets of non-sensitive items. The same sensitive item is added to the first list for one group and to the second list for the other group.

The Sri Lanka data contain one observed list. To illustrate how to fit a double-list model, make a synthetic second list by reversing the treatment assignment and resampling counts from the corresponding arm of the observed list. This second list is for demonstration only.

```r
set.seed(1)
srilanka_double <- srilanka
srilanka_double$treatment2 <- 1L - srilanka$treatment
srilanka_double$sexassault2 <- NA_integer_

for (arm in 0:1) {
  rows <- which(srilanka_double$treatment2 == arm)
  counts <- srilanka$sexassault[srilanka$treatment == arm]
  srilanka_double$sexassault2[rows] <-
    sample(counts, size = length(rows), replace = TRUE)
}
```

Set `prior = "double_list"` and give the names of the second count and treatment columns. Both lists in this example have three non-sensitive items.

```r
fit_double <- bayesICT(
  sexassault ~ 1,
  data = srilanka_double, treat = "treatment", J = 3,
  type = "outcome", list_variable_model = "saturated",
  prior = "double_list",
  double_list = "sexassault2", double_list_treat = "treatment2",
  nsim = 2000, warmup = 1000, nchain = 4, seeds = 314131
)

summary(fit_double, probs = c(0.025, 0.975))
```

```text
                                     mean se_mean      sd     2.5%    97.5%    n_eff    Rhat
Sensitive item:(Intercept)       -0.28084 0.00191 0.18029 -0.64035  0.06613 8929.380 0.99978
Sensitive item 2:(Intercept)     -0.10309 0.00206 0.17778 -0.45147  0.24598 7465.369 0.99996
Proportion affirm. on sensitive   0.40171 0.00077 0.07242  0.26083  0.54508 8842.075 0.99965
```

## Prevalence estimates

These posterior estimates come from the `Proportion affirm. on sensitive` row of each model summary in one run of the examples.

| Model | Posterior mean | 95% credible interval |
| --- | ---: | ---: |
| Single list, saturated | 28.9% | 9.9%–47.9% |
| Single list, parsimonious | 17.7% | 3.4%–31.6% |
| Double list, saturated (synthetic second list) | 40.2% | 26.1%–54.5% |

## Plotting the double-list fit

Use a trace plot to inspect how the chains move across iterations for the first list's control-count parameters (`psiM`) and the combined prevalence estimate (`pas`).

```r
plot(fit_double, type = "trace", pars = c("psiM", "pas"),
     main = "Double-list trace plots") +
  ggplot2::theme_grey(base_size = 10)
```

![MCMC traces for two control-count parameters and combined prevalence](man/Figures/srilanka-double-trace.png)

Use `type = "coef"` with `pars = "pas"` to plot the posterior median and the 80% and 95% credible intervals for the combined prevalence estimate.

```r
plot(fit_double, type = "coef", pars = "pas",
     main = "Double-list prevalence") +
  ggplot2::theme_grey(base_size = 10)
```

![Posterior median and 80% and 95% credible intervals for the double-list prevalence estimate](man/Figures/srilanka-double-prevalence.png)

# Resources

Report bugs or request features on the [GitHub issue tracker](https://github.com/handcock/bayeslist/issues).

- Handcock, M. S., Jackson, H. M. and Rendall, M. S. (2026). Bayesian Statistical Models for Item Count Data. *Association of Population Centers (APC) population centers Working Paper Series*, No. 2605. [DOI](https://doi.org/10.31235/osf.io/fh5k6_v1)
- Lu, X. and Traunmüller, R. (2026). Improving Studies of Sensitive Topics Using Prior Evidence: An Informative Bayesian Framework for List Experiments. *Political Science Research and Methods*. [DOI](https://doi.org/10.1017/psrm.2025.10084)
- Traunmüller, R., Kijewski, S., and Freitag, M. (2019). The Silent Victims of Sexual Violence during War: Evidence from a List Experiment in Sri Lanka. *Journal of Conflict Resolution*, 63(9), 2015–2042. [DOI](https://doi.org/10.1177/0022002719828053)
