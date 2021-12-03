
# **Supplementary material - Analysis for corallivore abundance**

## Recovery trajectories of oceanic reef ecosystems following multiple mass coral bleaching events

## *Marine Biology*

### Fanny Vessaz<sup>1,4</sup>, Charles J. Marsh<sup>7,8</sup>, Jude Bijoux<sup>2</sup>, Gilberte Gendron<sup>3,5</sup>, Christophe Mason-Parker<sup>4,6,\*</sup>

1 Blue Ventures  
2 Island Biodiversity and Conservation Centre, University of
Seychelles  
3 Seychelles National Parks Authority  
4 GlobalVision International Seychelles  
5 Sustainable Ocean Seychelles  
6 Marine Conservation Society Seychelles  
7 Department of Ecology and Evolutionary Biology, Yale University, New
Haven, CT, USA  
8 Center for Biodiversity and Global Change, Yale University, New Haven,
CT, USA  

\* <c_mason_parker@hotmail.com>

### 22/08/2021

Output of the RMarkdown scripts for carrying out the analyses outlined
in the manuscript along with results figures. A pdf version is attached
to the supplementary material, or an html version (recommended) with
better formatting is viewable at
<https://github.com/charliem2003/SeychellesReefRecovery/wiki> along with
analyses for all other taxonomic groups.

## Reading in and preparing data

First we will read in and explore the data. Then changes in corallivore
abundance will be modelled using generalised additive mixed-effects
models with poisson errors, accounting for the spatial structure of
sites in the random effects and seasonality using cyclic cubic spines.

``` r
# load necessary libraries
library(data.table)   # read in data using fread
library(dplyr)
library(outliers)     # grubb's test for outliers
library(ggplot2)
library(gridExtra)
library(sf)           # plotting spatial objects
library(mgcv)         # gam functions
library(itsadug)      # visualisation of model diagnostics
```

Read in and examine the data:

``` r
data <- fread("fishdata_TP.csv",
              select = c("co", "Surveyarea", "Sitenumber", "Year", "Month", "Substrate",
                         "Management", "Thermal_regime", "Depth", "sst", "rain",
                         "long", "lat"),
              colClasses = list("factor" = c("Sitenumber", "Substrate", "Management",
                                             "Thermal_regime", "Depth"),
                                "numeric" = c("co", "Surveyarea", "Year", "Month", "sst",
                                              "rain", "long", "lat")))
data <- dplyr::rename(data, Exposure = Thermal_regime, Precipitation = rain)
str(data)
```

    ## Classes 'data.table' and 'data.frame':   6405 obs. of  13 variables:
    ##  $ co           : num  5 4 9 15 5 1 14 14 54 2 ...
    ##  $ Surveyarea   : num  250 154 154 250 154 154 250 250 250 154 ...
    ##  $ Sitenumber   : Factor w/ 24 levels "1","10","11",..: 12 9 12 9 12 9 9 5 9 19 ...
    ##  $ Year         : num  2015 2008 2008 2013 2007 ...
    ##  $ Month        : num  3 11 12 7 6 5 8 7 2 3 ...
    ##  $ Substrate    : Factor w/ 2 levels "Carbonate","Granitic": 1 1 1 1 1 1 1 2 1 1 ...
    ##  $ Management   : Factor w/ 2 levels "protected","unprotected": 2 1 2 1 2 1 1 1 1 2 ...
    ##  $ Exposure     : Factor w/ 2 levels "Bay","Out": 2 1 2 1 2 1 1 2 1 2 ...
    ##  $ Depth        : Factor w/ 2 levels "Deep","Shallow": 1 1 1 1 2 2 1 1 2 1 ...
    ##  $ sst          : num  30.2 28.5 28.4 26 28.7 ...
    ##  $ Precipitation: num  10845 20297 37914 3189 17942 ...
    ##  $ long         : num  55.4 55.4 55.4 55.4 55.4 ...
    ##  $ lat          : num  -4.62 -4.64 -4.62 -4.64 -4.62 ...
    ##  - attr(*, ".internal.selfref")=<externalptr>

We have:

-   co = abundance of corallivores;
-   Surveyarea = area sampled;
-   Sitenumber = identity of site - this will be treated a random
    effect;
-   Year = samples span from 2005-2018;
-   Month = numeric of month;
-   Substrate = a 2-level factor of grantic or carbonate substrate;
-   Management = a 2-level factor of protected or unprotected location;
-   Exposure = a 2-level factor of whether site was located within bay
    or not;
-   Depth = a 2-level factor of deep or shallow depth. Samples from
    2005-06 do not have depth data;
-   sst = monthly sea surface temperature (SST);
-   Precipitation = monthly mean precipitation.

Treatments at sites are not spread geographically evenly.

``` r
gadm <- st_read("seychelles_outline.gpkg", quiet = TRUE)

sites <- data.frame(Substrate  = data$Substrate,
                    Management = data$Management,
                    Exposure   = data$Exposure,
                    Site       = data$Site,
                    lon        = data$long,
                    lat        = data$lat)
sites <- sites[!duplicated(sites), ]

sites <- st_as_sf(sites, coords = c("lon", "lat"),
                  crs = st_crs("+proj=longlat +datum=WGS84 +no_defs"))

ggplot() +
  lims(x = c(55.36, 55.44), y = c(-4.68, -4.56)) +
  geom_sf(data = gadm) +
  geom_sf(data = sites, aes(cex = Management, colour = Substrate, pch = Exposure))
```

![](Corallivore_abundance_files/figure-gfm/unnamed-chunk-3-1.png)<!-- -->

We therefore repeat analyses on a subsample of sites with greater
balance of design to confirm results.

``` r
sel <- c(8, 9, 10, 11, 13, 14, 15, 16, 18, 19)
sites$selected <- ifelse(sites$Site %in% sel, TRUE, FALSE)
dataSubset <- data[data$Sitenumber %in% sel, ]

ggplot() +
  lims(x = c(55.36, 55.40), y = c(-4.66, -4.62)) +
  geom_sf(data = gadm) +
  geom_sf(data = sites[sites$selected == TRUE, ],
          aes(cex = Management, colour = Substrate, pch = Exposure))
```

![](Corallivore_abundance_files/figure-gfm/unnamed-chunk-4-1.png)<!-- -->

### Examination of variables

There is one extreme outlier value in precipitation that needs to be
removed and clearly the abundance data will need poisson errors and
potentially also need transforming. We can use the anscombe
transformation for visualisation (2 \* sqrt(x + (3 / 8))),

``` r
data$coTrans <- 2 * sqrt(data$co + (3 / 8))
  
par(mfrow = c(2, 2), mar = c(4, 4, 1, 1))
hist(data$co, main = NULL, xlab = "Log corallivore abundance")
hist(data$coTrans, main = NULL, xlab = "Corallivore abundance (Anscombe-transformed)")
hist(data$sst, main = NULL, xlab = "Monthly sea surface temperature (SST)")
hist(data$Precipitation, main = NULL, xlab = "Monthly precipitation")
```

![](Corallivore_abundance_files/figure-gfm/unnamed-chunk-5-1.png)<!-- -->

This is confirmed by the grubb’s outlier test and the value must be
removed to enable model fitting, where as there are no major issues with
the monthly sea surface temperature (SST)

``` r
### SST
grubbs.test(data$sst)
## 
##  Grubbs test for one outlier
## 
## data:  data$sst
## G = 2.32752, U = 0.99915, p-value = 1
## alternative hypothesis: highest value 31.9049987792969 is an outlier

### Precipitation
grubbs.test(data$Precipitation)
## 
##  Grubbs test for one outlier
## 
## data:  data$Precipitation
## G = 9.36115, U = 0.98631, p-value < 2.2e-16
## alternative hypothesis: highest value 2031585 is an outlier
```

Remove the precipitation outlier

``` r
data <- data %>%
  filter(Precipitation < 1000000)
```

There is a clear non-linear effect of Year. We will also test, as with
the coral cover case, the interaction between time and substrate and
management type.

``` r
p1 <- ggplot(data, aes(Year, co, colour = Substrate)) +
  theme(legend.position = "bottom") +
  labs(x = "Year", y = "Corallivore abundance") +
  geom_point() +
  geom_smooth(method = "loess")

p2 <- ggplot(data, aes(Year, co, colour = Management)) +
  theme(legend.position = "bottom") +
  labs(x = "Year", y = "Corallivore abundance") +
  geom_point() +
  geom_smooth(method = "loess")

p3 <- ggplot(data, aes(Year, co, colour = Depth)) +
  theme(legend.position = "bottom") +
  labs(x = "Year", y = "Corallivore abundance") +
  geom_point() +
  geom_smooth(method = "loess")

p4 <- ggplot(data, aes(Year, co, colour = Exposure)) +
  theme(legend.position = "bottom") +
  labs(x = "Year", y = "Corallivore abundance") +
  geom_point() +
  geom_smooth(method = "loess")
grid.arrange(p1, p2, p3, p4, ncol = 2, nrow = 2)
```

![](Corallivore_abundance_files/figure-gfm/unnamed-chunk-8-1.png)<!-- -->

It is unlikely that non-linear terms are required for precipitation or
sea-surface temperature.

``` r
p1 <- ggplot(data, aes(sst, co, colour = Substrate)) +
  theme(legend.position = "bottom") +
  labs(x = "Monthly sea surface temperature (SST)", y = "Corallivore abundance") +
  geom_point() +
  geom_smooth(method = "loess")

p2 <- ggplot(data, aes(Precipitation, co, colour = Management)) +
  theme(legend.position = "bottom") +
  labs(x = "Monthly precipitation", y = "Corallivore abundance") +
  geom_point() +
  geom_smooth(method = "loess")
grid.arrange(p1, p2, ncol = 2, nrow = 1)
```

![](Corallivore_abundance_files/figure-gfm/unnamed-chunk-9-1.png)<!-- -->

And there are no major correlations between the continuous predictors.

``` r
pairs(~ sst + Precipitation + Year, data = data, panel = panel.smooth)
```

![](Corallivore_abundance_files/figure-gfm/unnamed-chunk-10-1.png)<!-- -->

## Model fitting

We investigate the change in Corallivore abundance using generalised
additive mixed-effects models with poisson errors. We will fit a random
effects structure of varying intercept of site, but not with varying
slopes as sites are geographically close together in relation to the
spatial structure of the climate variables. We are also interested in
the interactions between Year and Management, and Year and Substrate. We
need to add an offset for study area to control for differences from
sampling strategies that sampled different areas. Finally, we also need
to account for seasonality in the data provided by Month. We can fit
this using a cyclic cubic spline where the values at each end of the
spline are the same. Therefore we pass a k = 12 to reflect the number of
months in each cycle (see
<https://asbates.rbind.io/2019/05/03/gams-for-time-series/>).

As we have both year and month variables we will generate a new time
variable, YearMonth, which is the number of months since Oct Jan 2005
(the start of the study).

``` r
data$YearMonth <- (((data$Year - 2005) * 12) + data$Month) - 9
# the 9 is because the first surveys were in october

### Log the offset
data$logArea <- log(data$Surveyarea)
```

First the the full model, including an interaction smooth term between
Year (as YearMonth) and Management and Year and Substrate, the seasonal
effect of month, site as a random effect and the sampling area offset.

``` r
mod1 <- bam(co ~ offset(logArea) +
              Management + Substrate + sst + Precipitation + Depth + Exposure +
              s(YearMonth, by = Management) + s(YearMonth, by = Substrate) +
              s(Month, bs = "cc", k = 12) + s(Sitenumber, bs = "re"),
            method = "ML", family = "poisson", data = data)
```

There is a little skew in the residuals at larger values, although not
an enormous amount.

``` r
par(mfrow = c(1, 2))
check_resid(mod1, split_pred = "Sitenumber", select = c(1, 2), ask = FALSE)
```

![](Corallivore_abundance_files/figure-gfm/unnamed-chunk-13-1.png)<!-- -->

However, as we have used the negative binomial error distribution for
piscivores and herbivores we will also explore that for consistency. It
is very slighty better so we will persist with it.

``` r
mod1b <- bam(co ~ offset(logArea) +
               Management + Substrate + sst + Precipitation + Depth + Exposure +
               s(YearMonth, by = Management) + s(YearMonth, by = Substrate) +
               s(Month, bs = "cc", k = 12) + s(Sitenumber, bs = "re"),
             method = "ML", family = "nb", data = data)

par(mfrow = c(1, 2))
check_resid(mod1b, split_pred = "Sitenumber", select = c(1, 2), ask = FALSE)
```

![](Corallivore_abundance_files/figure-gfm/unnamed-chunk-14-1.png)<!-- -->

But potentially we may have some autocorrelation structure in the
residuals, potentially up to a lag of 3 or even 5.

``` r
acf_resid(mod1b)
```

![](Corallivore_abundance_files/figure-gfm/unnamed-chunk-15-1.png)<!-- -->

When using bam with generalised terms we can’t specify the rho value.
But we will try three potential AR terms, based on Month, Year, and
YearTime respectively

``` r
### 1. Month
dataAR <- start_event(data, column = "Month", event = c("Sitenumber"))
mod1AR1 <- bam(co ~ offset(logArea) +
                 Management + Substrate + sst + Precipitation + Depth + Exposure +
                 s(YearMonth, by = Management) + s(YearMonth, by = Substrate) +
                 s(Month, bs = "cc", k = 12) + s(Sitenumber, bs = "re"),
               method = "ML", family = "nb",
               data = dataAR, AR.start = dataAR$start.event)

### 2. Year
dataAR <- start_event(data, column = "Year", event = c("Sitenumber"))
mod1AR2 <- bam(co ~ offset(logArea) +
                 Management + Substrate + sst + Precipitation + Depth + Exposure +
                 s(YearMonth, by = Management) + s(YearMonth, by = Substrate) +
                 s(Month, bs = "cc", k = 12) + s(Sitenumber, bs = "re"),
               method = "ML", family = "nb",
               data = dataAR, AR.start = dataAR$start.event)

### 3. YearMonth
dataAR <- start_event(data, column = "YearMonth", event = c("Sitenumber"))
mod1AR3 <- bam(co ~ offset(logArea) +
                 Management + Substrate + sst + Precipitation + Depth + Exposure +
                 s(YearMonth, by = Management) + s(YearMonth, by = Substrate) +
                 s(Month, bs = "cc", k = 12) + s(Sitenumber, bs = "re"),
               method = "ML", family = "nb",
               data = dataAR, AR.start = dataAR$start.event)
```

The ACF plots

``` r
par(mfrow = c(2, 2), mar = c(4, 4, 4, 1))
acf_resid(mod1)
acf_resid(mod1AR1)
acf_resid(mod1AR2)
acf_resid(mod1AR3)
```

![](Corallivore_abundance_files/figure-gfm/unnamed-chunk-17-1.png)<!-- -->

And the pACF plots show that addressing the autocorrelation within month
has the largest effect, perhaps not a surprise as sites were sampled
over 2-3 month periods in summer and winter.

``` r
par(mfrow = c(2, 2), mar = c(4, 4, 4, 1))
pacf(resid(mod1)   , ylim = c(-0.03, 0.15), main = "pACF")
pacf(resid(mod1AR1), ylim = c(-0.03, 0.15), main = "pACF - Month")
pacf(resid(mod1AR2), ylim = c(-0.03, 0.15), main = "pACF - Year")
pacf(resid(mod1AR3), ylim = c(-0.03, 0.15), main = "pACF - YearMonth")
```

![](Corallivore_abundance_files/figure-gfm/unnamed-chunk-18-1.png)<!-- -->

The model diagnostics and the distribution of random intercepts

``` r
par(mfrow = c(2, 2))
check_resid(mod1AR1, split_pred = "Sitenumber", ask = FALSE, select = c(1, 2, 4))
plot(mod1AR1, select = 6)
```

![](Corallivore_abundance_files/figure-gfm/unnamed-chunk-19-1.png)<!-- -->

Now we can take a look at whether all the terms are necessary.

``` r
summary(mod1AR1)
```

    ## 
    ## Family: Negative Binomial(2.595) 
    ## Link function: log 
    ## 
    ## Formula:
    ## co ~ offset(logArea) + Management + Substrate + sst + Precipitation + 
    ##     Depth + Exposure + s(YearMonth, by = Management) + s(YearMonth, 
    ##     by = Substrate) + s(Month, bs = "cc", k = 12) + s(Sitenumber, 
    ##     bs = "re")
    ## 
    ## Parametric coefficients:
    ##                         Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)           -3.036e+00  4.193e-01  -7.240 5.02e-13 ***
    ## Managementunprotected -5.153e-01  1.746e-01  -2.951  0.00318 ** 
    ## SubstrateGranitic     -1.540e-01  1.282e-01  -1.201  0.22974    
    ## sst                   -2.183e-02  1.427e-02  -1.529  0.12623    
    ## Precipitation          2.287e-06  9.629e-07   2.375  0.01757 *  
    ## DepthShallow           1.077e-01  2.055e-02   5.242 1.64e-07 ***
    ## ExposureOut            2.822e-01  1.880e-01   1.501  0.13348    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                         edf    Ref.df       F  p-value    
    ## s(YearMonth):Managementprotected    7.90216  8.675249 120.790  < 2e-16 ***
    ## s(YearMonth):Managementunprotected  8.16194  8.798907 222.890  < 2e-16 ***
    ## s(YearMonth):SubstrateCarbonate     1.00105  1.002100  24.536 7.94e-07 ***
    ## s(YearMonth):SubstrateGranitic      0.00127  0.002531   0.028  0.99334    
    ## s(Month)                            3.13523 10.000000   2.413  0.00124 ** 
    ## s(Sitenumber)                      19.22035 20.000000  29.615  < 2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Rank: 76/77
    ## R-sq.(adj) =  0.426   Deviance explained = 37.6%
    ## -ML = 9166.3  Scale est. = 1         n = 6333

First we will explore the interaction between time and Substrate which
looks dubious (note as we have an AR1 model using AIC is unreliable) -
yes, this is a significant improvement

``` r
mod2  <- update(mod1AR1, .~. - s(YearMonth, by = Substrate))
compareML(mod1AR1, mod2, print.output = TRUE, suggest.report = TRUE)
```

    ## mod1AR1: co ~ offset(logArea) + Management + Substrate + sst + Precipitation + 
    ##     Depth + Exposure + s(YearMonth, by = Management) + s(YearMonth, 
    ##     by = Substrate) + s(Month, bs = "cc", k = 12) + s(Sitenumber, 
    ##     bs = "re")
    ## 
    ## mod2: co ~ Management + Substrate + sst + Precipitation + Depth + Exposure + 
    ##     s(YearMonth, by = Management) + s(Month, bs = "cc", k = 12) + 
    ##     s(Sitenumber, bs = "re") + offset(logArea)
    ## 
    ## Model mod2 preferred: lower ML score (12.286), and lower df (4.000).
    ## -----
    ##     Model    Score Edf Difference    Df
    ## 1 mod1AR1 9166.287  17                 
    ## 2    mod2 9154.001  13    -12.286 4.000
    ## 
    ## AIC difference: -22.59, model mod1AR1 has lower AIC.

Thermal regime also looks like it could potentially be removed.

``` r
summary(mod2)
```

    ## 
    ## Family: Negative Binomial(2.576) 
    ## Link function: log 
    ## 
    ## Formula:
    ## co ~ Management + Substrate + sst + Precipitation + Depth + Exposure + 
    ##     s(YearMonth, by = Management) + s(Month, bs = "cc", k = 12) + 
    ##     s(Sitenumber, bs = "re") + offset(logArea)
    ## 
    ## Parametric coefficients:
    ##                         Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)           -3.120e+00  3.996e-01  -7.808 6.77e-15 ***
    ## Managementunprotected -5.202e-01  1.746e-01  -2.979   0.0029 ** 
    ## SubstrateGranitic     -1.399e-01  1.281e-01  -1.092   0.2748    
    ## sst                   -1.915e-02  1.356e-02  -1.413   0.1577    
    ## Precipitation          2.207e-06  9.587e-07   2.302   0.0214 *  
    ## DepthShallow           1.087e-01  2.059e-02   5.278 1.35e-07 ***
    ## ExposureOut            2.905e-01  1.880e-01   1.545   0.1224    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                       edf Ref.df       F p-value    
    ## s(YearMonth):Managementprotected    7.885  8.666 118.542 < 2e-16 ***
    ## s(YearMonth):Managementunprotected  8.189  8.811 231.492 < 2e-16 ***
    ## s(Month)                            2.650 10.000   2.077 0.00172 ** 
    ## s(Sitenumber)                      19.219 20.000  29.571 < 2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =  0.424   Deviance explained = 37.3%
    ## -ML =   9154  Scale est. = 1         n = 6333

Including thermal regime is not a significant improvement to justify the
extra Edf.

``` r
mod3  <- update(mod2, .~. -Exposure)
compareML(mod2, mod3, print.output = TRUE, suggest.report = TRUE)
```

    ## mod2: co ~ Management + Substrate + sst + Precipitation + Depth + Exposure + 
    ##     s(YearMonth, by = Management) + s(Month, bs = "cc", k = 12) + 
    ##     s(Sitenumber, bs = "re") + offset(logArea)
    ## 
    ## mod3: co ~ Management + Substrate + sst + Precipitation + Depth + s(YearMonth, 
    ##     by = Management) + s(Month, bs = "cc", k = 12) + s(Sitenumber, 
    ##     bs = "re") + offset(logArea)

    ## Warning in sprintf(" ", h1): one argument not used by format ' '

    ## 
    ## Report suggestion: The Chi-Square test on the ML scores indicates that model mod2 is [not significantly?] better than model mod3 (X2(1.00)=0.277, p>.1).
    ## -----
    ##   Model    Score Edf Difference    Df p.value Sig.
    ## 1  mod3 9154.278  12                              
    ## 2  mod2 9154.001  13      0.277 1.000   0.457     
    ## 
    ## AIC difference: -0.01, model mod2 has lower AIC.

    ## Warning in compareML(mod2, mod3, print.output = TRUE, suggest.report = TRUE): Only small difference in ML...

What about substrate?

``` r
summary(mod3)
```

    ## 
    ## Family: Negative Binomial(2.576) 
    ## Link function: log 
    ## 
    ## Formula:
    ## co ~ Management + Substrate + sst + Precipitation + Depth + s(YearMonth, 
    ##     by = Management) + s(Month, bs = "cc", k = 12) + s(Sitenumber, 
    ##     bs = "re") + offset(logArea)
    ## 
    ## Parametric coefficients:
    ##                         Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)           -3.102e+00  4.010e-01  -7.734 1.20e-14 ***
    ## Managementunprotected -3.373e-01  1.345e-01  -2.508   0.0122 *  
    ## SubstrateGranitic     -4.241e-02  1.169e-01  -0.363   0.7167    
    ## sst                   -1.924e-02  1.356e-02  -1.419   0.1559    
    ## Precipitation          2.208e-06  9.587e-07   2.304   0.0213 *  
    ## DepthShallow           1.086e-01  2.059e-02   5.276 1.37e-07 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                       edf Ref.df       F p-value    
    ## s(YearMonth):Managementprotected    7.888  8.668 118.592 < 2e-16 ***
    ## s(YearMonth):Managementunprotected  8.187  8.810 231.378 < 2e-16 ***
    ## s(Month)                            2.649 10.000   2.109 0.00211 ** 
    ## s(Sitenumber)                      20.254 21.000  29.861 < 2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =  0.425   Deviance explained = 37.3%
    ## -ML = 9154.3  Scale est. = 1         n = 6333

Including substrate is not an improvement

``` r
mod4  <- update(mod3, .~. -Substrate)
compareML(mod3, mod4, print.output = TRUE, suggest.report = TRUE)
```

    ## mod3: co ~ Management + Substrate + sst + Precipitation + Depth + s(YearMonth, 
    ##     by = Management) + s(Month, bs = "cc", k = 12) + s(Sitenumber, 
    ##     bs = "re") + offset(logArea)
    ## 
    ## mod4: co ~ Management + sst + Precipitation + Depth + s(YearMonth, 
    ##     by = Management) + s(Month, bs = "cc", k = 12) + s(Sitenumber, 
    ##     bs = "re") + offset(logArea)

    ## Warning in sprintf(" ", h1): one argument not used by format ' '

    ## 
    ## Report suggestion: The Chi-Square test on the ML scores indicates that model mod3 is [not significantly?] better than model mod4 (X2(1.00)=0.396, p>.1).
    ## -----
    ##   Model    Score Edf Difference    Df p.value Sig.
    ## 1  mod4 9154.674  11                              
    ## 2  mod3 9154.278  12      0.396 1.000   0.374     
    ## 
    ## AIC difference: 0.08, model mod4 has lower AIC.

    ## Warning in compareML(mod3, mod4, print.output = TRUE, suggest.report = TRUE): Only small difference in ML...

And SST?

``` r
summary(mod4)
```

    ## 
    ## Family: Negative Binomial(2.576) 
    ## Link function: log 
    ## 
    ## Formula:
    ## co ~ Management + sst + Precipitation + Depth + s(YearMonth, 
    ##     by = Management) + s(Month, bs = "cc", k = 12) + s(Sitenumber, 
    ##     bs = "re") + offset(logArea)
    ## 
    ## Parametric coefficients:
    ##                         Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)           -3.115e+00  3.995e-01  -7.797 7.35e-15 ***
    ## Managementunprotected -3.490e-01  1.309e-01  -2.666   0.0077 ** 
    ## sst                   -1.928e-02  1.356e-02  -1.422   0.1551    
    ## Precipitation          2.207e-06  9.587e-07   2.302   0.0213 *  
    ## DepthShallow           1.086e-01  2.059e-02   5.276 1.37e-07 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                       edf Ref.df       F p-value    
    ## s(YearMonth):Managementprotected    7.887  8.667 118.615 < 2e-16 ***
    ## s(YearMonth):Managementunprotected  8.187  8.810 231.361 < 2e-16 ***
    ## s(Month)                            2.649 10.000   2.122 0.00208 ** 
    ## s(Sitenumber)                      21.225 22.000  28.866 < 2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =  0.425   Deviance explained = 37.3%
    ## -ML = 9154.7  Scale est. = 1         n = 6333

No, we should retain SST

``` r
mod5  <- update(mod4, .~. -sst)
compareML(mod4, mod5, print.output = TRUE, suggest.report = TRUE)
```

    ## mod4: co ~ Management + sst + Precipitation + Depth + s(YearMonth, 
    ##     by = Management) + s(Month, bs = "cc", k = 12) + s(Sitenumber, 
    ##     bs = "re") + offset(logArea)
    ## 
    ## mod5: co ~ Management + Precipitation + Depth + s(YearMonth, by = Management) + 
    ##     s(Month, bs = "cc", k = 12) + s(Sitenumber, bs = "re") + 
    ##     offset(logArea)

    ## Warning in sprintf("* ", h1): one argument not used by format '* '

    ## 
    ## Report suggestion: The Chi-Square test on the ML scores indicates that model mod4 is [marginally / significantly?] better than model mod5 (X2(1.00)=2.139, p0.039).
    ## -----
    ##   Model    Score Edf Difference    Df p.value Sig.
    ## 1  mod5 9156.813  10                              
    ## 2  mod4 9154.674  11      2.139 1.000   0.039  *  
    ## 
    ## AIC difference: -1.74, model mod4 has lower AIC.

    ## Warning in compareML(mod4, mod5, print.output = TRUE, suggest.report = TRUE): Only small difference in ML...

A final check of the diagnostics

``` r
par(mfrow = c(2, 2))
diagnostics(mod4, ask = FALSE, print.summary = FALSE, plot = c(1, 3, 4))
pacf(resid(mod4), ylim = c(-0.03, 0.15), main = "pACF")
```

![](Corallivore_abundance_files/figure-gfm/unnamed-chunk-28-1.png)<!-- -->

And a look at the partial effects of all remaining model terms

``` r
plot(mod4, pages = 1, all.terms = TRUE, shade = TRUE)
```

![](Corallivore_abundance_files/figure-gfm/unnamed-chunk-29-1.png)<!-- -->

### Check results with subsampled data

Finally, rebuild the model using only the subsampled data.

``` r
dataARsubset <- start_event(dataSubset, column = "Month", event = c("Sitenumber"))
dataARsubset$YearMonth <- (((dataARsubset$Year - 2005) * 12) + dataARsubset$Month) - 9
dataARsubset$logArea <- log(dataARsubset$Surveyarea)
mod3sub <- bam(co ~ offset(logArea) +
                 Management + sst + Precipitation + Depth +
                 s(YearMonth, by = Management) + 
                 s(Month, bs = "cc", k = 12) + s(Sitenumber, bs = "re"), 
               method = "ML", family = "nb",
               data = dataARsubset, AR.start = dataARsubset$start.event)
```

    ## Warning: contrasts dropped from factor Sitenumber due to missing levels

``` r
summary(mod3sub)
```

    ## 
    ## Family: Negative Binomial(2.711) 
    ## Link function: log 
    ## 
    ## Formula:
    ## co ~ offset(logArea) + Management + sst + Precipitation + Depth + 
    ##     s(YearMonth, by = Management) + s(Month, bs = "cc", k = 12) + 
    ##     s(Sitenumber, bs = "re")
    ## 
    ## Parametric coefficients:
    ##                         Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)           -2.085e+00  6.729e-01  -3.098  0.00197 ** 
    ## Managementunprotected -5.407e-01  1.886e-01  -2.867  0.00418 ** 
    ## sst                   -5.551e-02  2.312e-02  -2.401  0.01644 *  
    ## Precipitation          8.597e-08  7.744e-08   1.110  0.26708    
    ## DepthShallow           1.295e-01  3.213e-02   4.029 5.76e-05 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                      edf Ref.df      F p-value    
    ## s(YearMonth):Managementprotected   7.707  8.558 92.139 < 2e-16 ***
    ## s(YearMonth):Managementunprotected 7.922  8.671 69.576 < 2e-16 ***
    ## s(Month)                           3.364 10.000  2.572 0.00153 ** 
    ## s(Sitenumber)                      7.749  8.000 37.656 < 2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =  0.437   Deviance explained = 43.3%
    ## -ML = 3804.8  Scale est. = 1         n = 2590

The results of the model are very similar to that using the full data
set, with the only difference that of the effects of precipitation,
suggesting the full model is robust to it’s unbalanced design.

## Plot the response curves

These are the summed effects (excluding the random effects). There is
clearly a strong effect of management, but although depth was
significant the effect size is very small.

``` r
ddCoral <- expand.grid(YearMonth = seq(1, max(data$YearMonth), 1),
                  Month = 6,
                  Precipitation = mean(data$Precipitation),
                  sst = mean(data$sst),
                  Management = c("protected", "unprotected"),
                  Depth = c("Deep", "Shallow"),
                  Sitenumber = 23,
                  logArea = mean(data$logArea))
pred <- predict(mod4, newdata = ddCoral, se = TRUE, terms = NULL, type = "response",
                 exclude = "s(Sitenumber)")
ddCoral$pred <- pred$fit
ddCoral$ll   <- pred$fit - pred$se.fit
ddCoral$ul   <- pred$fit + pred$se.fit

### raw means
means <- data %>%
  group_by(Management, Depth, Year) %>%
  summarise(mean = mean(co), se = sd(co) / length(co))
```

    ## `summarise()` has grouped output by 'Management', 'Depth'. You can override using the `.groups` argument.

``` r
means$YearMonth <- ((means$Year - 2004) * 11) - 6

### plot
p <- ggplot() +
  theme(panel.grid = element_blank(),
        panel.background = element_rect(fill = NA, colour = "black"),
        axis.text.x = element_text(angle = 90, hjust = 0.1),
        legend.position = "bottom") +
  facet_grid( ~ Depth) +
  scale_x_continuous(breaks = seq(4, 158, 12), labels = 2006:2018) +
  labs(x = "Year", y = "Fitted corallivore abundance") +
  geom_ribbon(data = ddCoral,
              aes(YearMonth, pred, ymin = ll, ymax = ul,
                  group = Management, colour = Management),
              alpha = 0.25, colour = NA) +
  geom_line(data = ddCoral,
            aes(YearMonth, pred, ymin = ll, ymax = ul,
                group = Management, colour = Management),
            show.legend = TRUE, lwd = 2)
```

    ## Warning: Ignoring unknown aesthetics: ymin, ymax

``` r
p + geom_point(data = means,
               aes(x = YearMonth, y = mean, group = Management, colour = Management)) +
  geom_errorbar(data = means,
                aes(x = YearMonth, y = mean, ymin = mean - se, ymax = mean + se,
                    group = Management, colour = Management), width = 0.3) +
  geom_line(data = means,
            aes(x = YearMonth, y = mean, group = Management, colour = Management))
```

![](Corallivore_abundance_files/figure-gfm/unnamed-chunk-31-1.png)<!-- -->

``` r
sessionInfo()
```

    ## R version 4.1.2 (2021-11-01)
    ## Platform: x86_64-pc-linux-gnu (64-bit)
    ## Running under: Linux Mint 20.2
    ## 
    ## Matrix products: default
    ## BLAS:   /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.9.0
    ## LAPACK: /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.9.0
    ## 
    ## locale:
    ##  [1] LC_CTYPE=en_GB.UTF-8       LC_NUMERIC=C              
    ##  [3] LC_TIME=en_GB.UTF-8        LC_COLLATE=en_GB.UTF-8    
    ##  [5] LC_MONETARY=en_GB.UTF-8    LC_MESSAGES=en_GB.UTF-8   
    ##  [7] LC_PAPER=en_GB.UTF-8       LC_NAME=C                 
    ##  [9] LC_ADDRESS=C               LC_TELEPHONE=C            
    ## [11] LC_MEASUREMENT=en_GB.UTF-8 LC_IDENTIFICATION=C       
    ## 
    ## attached base packages:
    ## [1] stats     graphics  grDevices utils     datasets  methods   base     
    ## 
    ## other attached packages:
    ##  [1] itsadug_2.4       plotfunctions_1.4 mgcv_1.8-38       nlme_3.1-152     
    ##  [5] sf_1.0-4          gridExtra_2.3     ggplot2_3.3.5     outliers_0.14    
    ##  [9] dplyr_1.0.7       data.table_1.14.2
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] tidyselect_1.1.1   xfun_0.28          purrr_0.3.4        splines_4.1.2     
    ##  [5] lattice_0.20-45    colorspace_2.0-2   vctrs_0.3.8        generics_0.1.1    
    ##  [9] htmltools_0.5.2    s2_1.0.7           yaml_2.2.1         utf8_1.2.2        
    ## [13] rlang_0.4.12       e1071_1.7-9        pillar_1.6.4       glue_1.5.0        
    ## [17] withr_2.4.2        DBI_1.1.1          wk_0.5.0           lifecycle_1.0.1   
    ## [21] stringr_1.4.0      munsell_0.5.0      gtable_0.3.0       codetools_0.2-18  
    ## [25] evaluate_0.14      labeling_0.4.2     knitr_1.36         fastmap_1.1.0     
    ## [29] class_7.3-19       fansi_0.5.0        highr_0.9          Rcpp_1.0.7        
    ## [33] KernSmooth_2.23-20 scales_1.1.1       classInt_0.4-3     farver_2.1.0      
    ## [37] digest_0.6.28      stringi_1.7.5      grid_4.1.2         tools_4.1.2       
    ## [41] magrittr_2.0.1     proxy_0.4-26       tibble_3.1.6       crayon_1.4.2      
    ## [45] pkgconfig_2.0.3    ellipsis_0.3.2     Matrix_1.3-4       assertthat_0.2.1  
    ## [49] rmarkdown_2.11     R6_2.5.1           units_0.7-2        compiler_4.1.2
