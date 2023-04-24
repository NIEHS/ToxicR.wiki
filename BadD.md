
## Continuous Data With Issues

The standard EPA workflow has problems with data where the likelihood
is weakly identified for the model.  Unfortunately, this issue occurs with most 
dose-response data.  The reason: we usually have 3 dose groups plus the
background dose, and we fit dose-response models with $3+$ parameters. 
When you have a non-linear model, there is a reasonable probability you will not
have a well defined model!


```r
library(knitr)

doses<- c(0,0,0,0,0.156,0.156,0.156,0.3125,0.3125,0.3125,
          0.625,0.625,0.625,1.25,1.25,1.25,2.5,2.5,2.5,5,5,
          5,5,10,10,10,10,20,20,20,20)

resp <- c(3.972915,3.866893,3.772929,3.417624,3.473904,3.978128,3.917840,
          3.976679,3.721169,3.637042,4.097541,3.602818,3.544474,3.680584,
          3.335199,3.986959,2.526221,2.837538,3.643890,3.345252,3.543438,
          2.957502,2.916890,3.665053,2.334471,2.962853,3.015622,2.840253,
          2.707142,2.711778,3.084766)

means <- aggregate(x=resp,by=list(doses),FUN=mean)
sds   <- aggregate(x=resp,by=list(doses),FUN=sd)
library(ggplot2)
M2           <- matrix(0,nrow=nrow(sds),ncol=4)
colnames(M2) <- c("Dose","Resp","N","StDev")
library(ToxicR)
M2[,1] <- means$Group.1
M2[,2] <- means$x
M2[,3] <- as.numeric(table(doses))
M2[,4] <- sds$x
```

### The Data

The following data comes from toxicogenomic PFOA exposure data from Gwinn et al. (2020),
where  we investigate the GLIPR1 receptor's response. This study is unique in that we have 8 
non-control dose groups, which is rare. Note: in this case, the model is still
ill-defined, and this behavior happens all of the time in toxicogenomic data when you have
3000+ dose-responses to fit.  Let's look at the fits; where we note that all models
fit the data acceptably. 


```r
model1 = single_continuous_fit(M2[,1,drop=FALSE], M2[,2:4], BMR_TYPE="sd", BMR=1, 
                              distribution = "normal",fit_type="mle",model_type = "exp-5",degree=2)
AIC_exp5 = -model1$maximum + 2*summary(model1)$GOF[1,2]

model2 = single_continuous_fit(M2[,1,drop=FALSE], M2[,2:4], BMR_TYPE="sd", BMR=1,
                              distribution = "normal",fit_type="mle",model_type =                                    "hill",degree=2)
AIC_hill = -model2$maximum + 2*summary(model2)$GOF[1,2]

model3 = single_continuous_fit(M2[,1,drop=FALSE], M2[,2:4], BMR_TYPE="sd", BMR=1, 
                              distribution = "normal",fit_type="mle",model_type = "polynomial",degree=1)
```

```
## WARNING: Polynomial models may provide unstable estimates because of possible non-monotone behavior.
```

```r
AIC_lin = -model3$maximum + 2*summary(model3)$GOF[1,2]
G = matrix( c(model1$bmd,model2$bmd,model3$bmd),byrow=TRUE,ncol=3)
colnames(G) <- c("BMD","BMDL","BMDU")
b <- data.frame(Model=c("Exponential 5","Hill","Linear") ,AIC=c(AIC_exp5,AIC_hill,AIC_lin),
                BMD = G[,1],BMDL=G[,2],BMDU=G[,3])

kable(b,digits=3)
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
## Hill Distribution: Normal                                     			2.09 (0.79 ,6.90) 	 0.365
## Exponential-3 Distribution: Normal                            			5.53 (1.48 ,13.49) 	 0.312
## Exponential-5 Distribution: Normal                            			4.92 (1.48 ,14.80) 	 0.152
## Power Distribution: Normal                                    			7.74 (2.17 ,17.34) 	 0.077
## Exponential-5 Distribution: Log-Normal                        			7.47 (2.12 ,21.77) 	 0.050
## Exponential-3 Distribution: Log-Normal                        			8.69 (2.78 ,19.18) 	 0.043
## Hill Distribution: Normal-NCV                                 			5.67 (1.22 ,31.89) 	 0.000
## Exponential-3 Distribution: Normal-NCV                        			13.48 (4.17 ,42.33) 	 0.000
## Exponential-5 Distribution: Normal-NCV                        			11.16 (3.48 ,5652.24) 	 0.000
## Power Distribution: Normal-NCV                                			14.62 (5.87 ,31.39) 	 0.000
## ___________________________________________________________________________________________
## Model Average BMD: 14.62 (5.87, 31.39) 90.0% CI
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
## Gamma-EFSA Distribution: Normal                               			8.56 (2.90 ,54.07) 	 0.241
## LMS Distribution: Normal                                      			5.46 (1.86 ,96.05) 	 0.212
## Hill-Aerts Distribution: Normal                               			4.94 (1.80 ,1104.76) 	 0.193
## Exponential-Aerts Distribution: Normal                        			4.94 (1.78 ,441.19) 	 0.079
## Inverse Exponential-Aerts Distribution: Normal                			3.95 (1.84 ,1504.71) 	 0.074
## Lognormal-Aerts Distribution: Normal                          			4.84 (1.92 ,86.06) 	 0.072
## LMS Distribution: Log-Normal                                  			14.74 (3.39 ,426.38) 	 0.029
## Hill-Aerts Distribution: Log-Normal                           			16.54 (3.29 ,26216.65) 	 0.023
## Logistic-Aerts Distribution: Normal                           			14.42 (6.64 ,28.76) 	 0.020
## Gamma-EFSA Distribution: Log-Normal                           			12.69 (3.49 ,69.68) 	 0.012
## Exponential-Aerts Distribution: Log-Normal                    			17.41 (3.98 ,95.44) 	 0.011
## Probit-Aerts Distribution: Normal                             			15.01 (6.67 ,26.55) 	 0.011
## Inverse Exponential-Aerts Distribution: Log-Normal            			17.13 (3.63 ,36821.54) 	 0.009
## Lognormal-Aerts Distribution: Log-Normal                      			27.81 (3.57 ,430.48) 	 0.008
## Logistic-Aerts Distribution: Log-Normal                       			19.94 (9.32 ,36.87) 	 0.003
## Probit-Aerts Distribution: Log-Normal                         			18.71 (7.75 ,35.33) 	 0.002
## ___________________________________________________________________________________________
## Model Average BMD: 19.94 (9.32, 36.87) 90.0% CI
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
