# Semiparametric Weighted Spline Regression (SWSR) to Accommodate Time-Varying Placebo Effects in Phase 3 Clinical Trials
Authors: Tianyu Zhan and Yihua Gu

## 1. The Motivating Question:
Confirmatory Phase 3 trials typically run for several years, and the underlying placebo effect often drifts during recruitment. Reasons include evolving standard of care, seasonal effects, changes in the patient population, large fluctuations from the natural disease course, and variation in physician evaluation. Traditional analysis methods may have an inflated type I error rate and may lose power to detect a real treatment effect. 

## 2. Introduction of Semiparametric Weighted Spline Regression (SWSR):

We consider SWSR (Semiparametric Weighted Spline Regression) to make statistical inferences about the treatment effect with a parametric form, and to model the time-varying placebo effects nonparametrically using B-splines (Zhan and Gu, 2026). SWSR has several features: (1) It can properly control the type I error rate at the nominal level, and can accurately estimate the treatment effect with good coverage probability, especially under heteroscedasticity with unequal variances; (2) SWSR has an overall better power performance and a smaller standard error of the treatment effect estimation as compared to some alternative methods; (3) SWSR is robust to model misspecification of the time-varying effects. 

## 3. Illustration of SWSR: 

### 3.1. Setup:

Consider a two-group randomized clinical trial of a total sample size $N$ with placebo $p$ and treatment $t$. Let $a_i$ denote the treatment indicator for patient $i$ ($i = 1, ..., N$), taking a value of $1$ if randomized to treatment, and $0$ if randomized to placebo. We assume that the response $y_{i}$ for patient $i$ follows a Normal distribution, 

$$
y_{i} \sim \mathcal{N}\left(\mu_{i}, \sigma_i^2\right),
$$

where $\sigma_i$ is equal to $\sigma_p$ if $a_i = 0$, and $\sigma_t$ if $a_i = 1$. The standard deviations $\sigma_i$ is the same within each group. The mean parameter $\mu_{i}$ is defined as

$$
\mu_{i} = f(t_{i}) + a_i\theta, 
$$

where $t_{i}$ is the data collection time of $y_{i}$. The functional form of $f(t)$ is unknown. The parameter $\theta$ is interpreted as the treatment effect or treatment difference between the treatment group $t$ and the placebo group $p$. Our objectives are to test whether $\theta$ is larger than zero under a specified significance level $\alpha$, and to provide a point estimate of $\theta$, based on observed data $x = \left( y_i, t_i, a_i \right)_{i=1}^N$.

### 3.2. SWSR:

SWSR (Semiparametric Weighted Spline Regression) makes statistical inference and hypothesis testing on $\theta$ with a nonparametric form of $f(t)$ modeled by B-splines. 

We first provide a short review of the B-splines, with more details found in in
De Boor (1978) and Fahrmeir et al. (2013). The following working model of $\widetilde{f}(t; k, d, \boldsymbol{\gamma})$ is constructed to estimate the non-linear function $f(t)$,

$$
\widetilde{f}(t; k, d, \boldsymbol{\gamma}) = \sum_{j=1}^{k+d+1}\gamma_j B^d_j(t),
$$

where $k$ is the number of internal knots (excluding boundary knots), $d$ is the degree (e.g., $3$ for cubic B-splines), $\gamma_j$ is the $j$-th coefficient of $\boldsymbol{\gamma}$ to be estimated, and $B^d_j(t)$ is the $j$-th B-spline basis defined by recursive equations from degree $0$ up to $d$. 

Implementation steps of SWSR are summarized as follows.

1. Conduct cross-validation to select $k$ and $d$ in $\widetilde{f}(t; k, d, \boldsymbol{\gamma})$.
   1. Generate 5-fold cross-validation samples.
   2. For given $k_c$ and $d_c$, $c = 1, ..., C$, fit an unweighted spline regression with the model.
   3. Compute the weight $w_i$ for patient $i$ as the inverse of the mean of squared residuals from the same group $p$ or $t$.
   4. Within each training dataset,
      1. Fit a weighted spline regression with the working model and weights $\left( w_i \right)_{i=1}^N$. 
      2. Compute the mean squared error (MSE) of the weighted spline regression from the corresponding validation dataset.
   5. Calculate the average of MSEs from all validation datasets for given $k_c$ and $d_c$.
   6. Select $k_s$ and $d_s$ for $s$ among $1, ..., C$ with the smallest average validation MSE.
2. Implement the model fitting with $\widetilde{f}(t; k_s, d_s)$ on all observed data $x = \left( y_i, t_i, a_i\right)_{i=1}^N$ to obtain $\widehat{\theta}$ and its corresponding standard error (SE). 

## 4. A Case Study:

### 4.1. Data:

In this section, we apply SWSR to a Phase 3 clinical trial of evaluating a new treatment versus placebo in treating Hidradenitis Suppurativa (HS). The endpoint of interest is the negative percent change from baseline in total abscess and inflammatory nodule count (PCHG-AN) at Week 16, where a higher value corresponds to a better clinical response. We assume the time-varying placebo effect $f(t)$ as

$$
f(t) = 0.36-0.021 \times t+0.00065 \times t^2.
$$

We consider a Phase 3 clinical trial conducted during this time interval from $0$ to $30$ months with $N_p = N_t = 400$ with $\sigma_p = \sigma_t = 0.3$. The treatment effect $\theta$ is set to 0.12. In the first step of SWSR, we consider four candidate sets of hyperparameters for cross-validation: 

1. $k=1, d=1$,
2. $k=1, d=2$,
3. $k=5, d=2$,
4. $k=5, d=3$.

### 4.2. Results:

After sourcing `COMPASS_SWSR.R` in **R**, we obtain the point estimate of $\theta$ as $0.129$, and p-value as $2.8 \times 10^{-10}$ for hypothesis testing.  

## Reference:

Zhan, T., & Gu, Y. (2026). Semiparametric Weighted Spline Regression (SWSR) in Confirmatory Clinical Trials with Time-Varying Placebo Effects. Journal of Computational and Graphical Statistics, 35(1), 111-118.

De Boor, C. (1978). A practical guide to splines. New York: springer.

Fahrmeir, L., Kneib, T., Lang, S., & Marx, B. (2013). Regression: Models, Methods and Applications (pp. 349-412). Springer.










