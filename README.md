# Semiparametric Weighted Spline Regression (SWSR) to Accommodate Time-Varying Placebo Effects in Phase 3 Clinical Trials
Authors: Tianyu Zhan and Yihua Gu

## 1. The Motivating Question:
Confirmatory Phase 3 trials typically run for several years, and the underlying placebo effect often drifts during recruitment. Reasons include evolving standard of care, seasonal effects, changes in the patient population, large fluctuations from the natural disease course, and from variation in physician evaluation. Traditional analysis methods may have an inflated type I error rate and may lose power to detect a real treatment effect. 

## 2. Introduction of Semiparametric Weighted Spline Regression (SWSR):

Placebo data pooled from several HS trials spanning two years showed such fluctuations clearly. The commonly used analyses either ignore the time drift or assume a known parametric form for it (linear, polynomial, or logistic), and randomization tests that guard against drift can lose power. When the true placebo trend deviates from the assumed form, these methods may not control the type I error rate and may lose power to detect a real treatment effect. Because the placebo trend is unknown, a pre-specified analysis method is needed that keeps the type I error rate at the nominal level, retains high power, and is robust to nonlinear time-varying placebo effects. SWSR addresses this by estimating the treatment effect parametrically while modeling the placebo trend nonparametrically with B-splines.














