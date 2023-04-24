---
title: "Problem Data Sets"
author: "Matt Wheeler"
date: "April 23, 2023"
output: html_document
---



## Data With Issues

The standard EPA workflow has problems with data where the likelihood
is weakly identified for the model.  Unfortunately, this issue occurs with most 
dose-response data.  The reason: we usually have 3 dose groups plus the
background dose, and we fit dose-response models with $3+$ parameters. 
When you have a non-parametric model, there is a reasonable probability you will not
have awell defined model!



### The Data

The following data comes from toxicogenomic PFOA exposure data from Gwinn et al. (2020),
where  we investigate the GLIPR1 receptor's response. This study is unique in that we have 8 
non-control dose groups, which is rare. Note: in this case, the model is still
ill-defined, and this behavior happens all of the time in toxicogenomic data when you have
3000+ dose-responses to fit.  Let's look at the fits; where we note that all models
fit the data acceptably. 


```
## WARNING: Polynomial models may provide unstable estimates because of possible non-monotone behavior.
```



|Model         |   AIC|   BMD|  BMDL|   BMDU|
|:-------------|-----:|-----:|-----:|------:|
|Exponential 5 | 2.391| 1.583| 0.871|  2.439|
|Hill          | 2.390| 1.359| 1.148|  2.395|
|Linear        | 1.102| 7.681| 5.472| 12.798|

We would pick the AIC with the EPA's default approach, but this is problematic. The data 
have an asymptote; a linear model is not biologically reasonable because it does not 
pick up this asymptote.  Look at the following three plots fit using maximum likelihood
estimation. The two models that allow for an asymptote (Hill and Exponential-5) have a much lower
BMD (1.38 (0.87) and 1.58 (1.15)) as compared to the Linear model (7.68 (5.47)). 


```r
plot(model1)
```

![](BadD_files/figure-html/unnamed-chunk-1-1.png)<!-- -->

```r
plot(model2)
```

![](BadD_files/figure-html/unnamed-chunk-1-2.png)<!-- -->

```r
plot(model3)
```

![](BadD_files/figure-html/unnamed-chunk-1-3.png)<!-- -->

The issue comes from the fact that the linear model is too simple, 
but it describes the data well 'enough' given the variability. Further
issues come from the fact that there is no information on the 'shape' parameter.
For the Hill model, $$f(dose) = a + \frac{b \times dose^d}{c^d + dose^d},$$ this 
is parameter $d.$ One can analyze the profile likelihood of this parameter
as done in Wheeler (2023). 

![](BadD_files/figure-html/unnamed-chunk-2-1.png)<!-- -->

After $d > 5$ there is essentially no information, but there really isn't any information. For $d=1,$ the log-likelihood is only 0.3 different than the maximum likelihood estimate. This difference is not statistically significant!


## Bayesian Methods

The problem disappears after adding a little Bayesian information.  In fact, 
if I add a diffuse caucy prior over the shape parameter, we get a unique maximum. 
Now we get a best estimate of about $1.6,$ which produces an entirely different
dose-response curve. 


![](BadD_files/figure-html/unnamed-chunk-3-1.png)<!-- -->




```r
prior <- create_prior_list(normprior(0,1,-100,100),
                           normprior(0,1,-1e4,1e4),
                           lnormprior(0,1, 0, 100),
                           cauchyprior(0,1,0,18),
                           normprior(0, 10,-100,100));

p_hill_norm = create_continuous_prior(prior,"hill","normal")

cauchy_hill = single_continuous_fit(M2[,1,drop=FALSE], M2[,2:4], BMR_TYPE="sd", BMR=1,
                              distribution = "normal",fit_type="laplace",prior=p_hill_norm)

plot(cauchy_hill)
```

![](BadD_files/figure-html/unnamed-chunk-4-1.png)<!-- -->

## Model Averaging

A Bayesian solution doesn't necessarily obviate the model selection problem. 
What do you do when multiple models are 'equal?' In the above, the AIC only differed
by about 1. The best solution when using parametric models is to use 
model averaging. With ToxicR this is relatively simply done 


```r
MA_ORIG = ma_continuous_fit(M2[,1,drop=FALSE], M2[,2:4], BMR_TYPE="sd", BMR=1,fit_type="mcmc", 
                            EFSA=FALSE)
```

```
## NOTE: Parameter 'c' added to prior list. It is not used in the analysis.
## NOTE: Parameter 'c' added to prior list. It is not used in the analysis.
## NOTE: Parameter 'c' added to prior list. It is not used in the analysis.
```

```r
summary(MA_ORIG)
```

```
## Summary of single MA BMD
## 
## Individual Model BMDS
## Model                                                            		 BMD (BMDL, BMDU)	Pr(M|Data)
## ___________________________________________________________________________________________
## Hill Distribution: Normal                                     			3.56 (0.91 ,13.91) 	 0.365
## Exponential-3 Distribution: Normal                            			5.17 (1.47 ,13.50) 	 0.312
## Exponential-5 Distribution: Normal                            			5.08 (1.51 ,13.27) 	 0.152
## Power Distribution: Normal                                    			7.75 (2.28 ,17.58) 	 0.077
## Exponential-5 Distribution: Log-Normal                        			7.24 (2.27 ,17.75) 	 0.050
## Exponential-3 Distribution: Log-Normal                        			9.47 (2.79 ,22.91) 	 0.043
## Hill Distribution: Normal-NCV                                 			4.33 (0.96 ,31.07) 	 0.000
## Exponential-3 Distribution: Normal-NCV                        			12.86 (4.34 ,37.72) 	 0.000
## Exponential-5 Distribution: Normal-NCV                        			10.95 (3.33 ,345.33) 	 0.000
## Power Distribution: Normal-NCV                                			13.86 (5.48 ,32.01) 	 0.000
## ___________________________________________________________________________________________
## Model Average BMD: 13.86 (5.48, 32.01) 90.0% CI
```

```r
MA_EFSA = ma_continuous_fit(M2[,1,drop=FALSE], M2[,2:4], BMR_TYPE="sd", BMR=2,EFSA=TRUE,
                            fit_type = "mcmc")
summary(MA_EFSA)
```

```
## Summary of single MA BMD
## 
## Individual Model BMDS
## Model                                                            		 BMD (BMDL, BMDU)	Pr(M|Data)
## ___________________________________________________________________________________________
## Gamma-EFSA Distribution: Normal                               			10.62 (4.25 ,28.61) 	 0.241
## LMS Distribution: Normal                                      			5.36 (1.91 ,128.43) 	 0.212
## Hill-Aerts Distribution: Normal                               			5.17 (1.83 ,2893.77) 	 0.193
## Exponential-Aerts Distribution: Normal                        			4.32 (1.80 ,826.18) 	 0.079
## Inverse Exponential-Aerts Distribution: Normal                			4.45 (1.90 ,5825.01) 	 0.074
## Lognormal-Aerts Distribution: Normal                          			5.28 (2.13 ,94.45) 	 0.072
## LMS Distribution: Log-Normal                                  			16.96 (3.29 ,1705.31) 	 0.029
## Hill-Aerts Distribution: Log-Normal                           			16.16 (3.21 ,23403.39) 	 0.023
## Logistic-Aerts Distribution: Normal                           			14.41 (5.97 ,28.99) 	 0.020
## Gamma-EFSA Distribution: Log-Normal                           			15.12 (5.20 ,131.63) 	 0.012
## Exponential-Aerts Distribution: Log-Normal                    			18.40 (3.75 ,106.97) 	 0.011
## Probit-Aerts Distribution: Normal                             			14.38 (5.31 ,26.37) 	 0.011
## Inverse Exponential-Aerts Distribution: Log-Normal            			21.81 (3.62 ,22070.46) 	 0.009
## Lognormal-Aerts Distribution: Log-Normal                      			25.19 (3.73 ,565.33) 	 0.008
## Logistic-Aerts Distribution: Log-Normal                       			21.00 (10.57 ,44.91) 	 0.003
## Probit-Aerts Distribution: Log-Normal                         			20.74 (11.25 ,40.01) 	 0.002
## ___________________________________________________________________________________________
## Model Average BMD: 21.00 (10.57, 44.91) 90.0% CI
```

We now use the models proposed by the European Food Safety Authority. Using *EFSA=FALSE* you 
can use the origional models. 


```r
plot(MA_ORIG)
```

```
## Scale for x is already present.
## Adding another scale for x, which will replace the existing scale.
```

![](BadD_files/figure-html/unnamed-chunk-6-1.png)<!-- -->

```r
plot(MA_EFSA)
```

```
## Scale for x is already present.
## Adding another scale for x, which will replace the existing scale.
```

```
## Warning: Removed 1 rows containing missing values (`geom_text()`).
## Removed 1 rows containing missing values (`geom_text()`).
## Removed 1 rows containing missing values (`geom_text()`).
## Removed 1 rows containing missing values (`geom_text()`).
## Removed 1 rows containing missing values (`geom_text()`).
## Removed 1 rows containing missing values (`geom_text()`).
```

![](BadD_files/figure-html/unnamed-chunk-6-2.png)<!-- -->
