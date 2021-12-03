
# **Supplementary material - Analysis for piscivore abundance**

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

First we will read in and explore the data. Then changes in piscivore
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
              select = c("pi", "Surveyarea", "Sitenumber", "Year", "Month", "Substrate",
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
    ##  $ pi           : int  3 6 2 0 0 1 6 6 10 5 ...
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

-   pi = abundance of piscivores;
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

![](Piscivore_abundance_files/figure-gfm/unnamed-chunk-3-1.png)<!-- -->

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

![](Piscivore_abundance_files/figure-gfm/unnamed-chunk-4-1.png)<!-- -->

### Examination of variables

There is one extreme outlier value in precipitation that needs to be
removed and clearly the abundance data will need poisson errors and
potentially also need transforming. We can use the anscombe
transformation for visualisation (2 \* sqrt(x + (3 / 8))),

``` r
data$piTrans <- 2 * sqrt(data$pi + (3 / 8))
  
par(mfrow = c(2, 2), mar = c(4, 4, 1, 1))
hist(data$pi, main = NULL, xlab = "Log piscivore abundance")
hist(data$piTrans, main = NULL, xlab = "piscivore abundance (Anscombe-transformed)")
hist(data$sst, main = NULL, xlab = "Monthly sea surface temperature (SST)")
hist(data$Precipitation, main = NULL, xlab = "Monthly precipitation")
```

![](Piscivore_abundance_files/figure-gfm/unnamed-chunk-5-1.png)<!-- -->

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

There is a clear non-linear effect of Year. We will also investigate
potential differences in slopes of Year with Management and Substrate
types.

``` r
p1 <- ggplot(data, aes(Year, piTrans, colour = Substrate)) +
  theme(legend.position = "bottom") +
  labs(x = "Year", y = "Anscombe transformed piscivore abundance") +
  geom_point() +
  geom_smooth(method = "loess")

p2 <- ggplot(data, aes(Year, piTrans, colour = Management)) +
  theme(legend.position = "bottom") +
  labs(x = "Year", y = "Anscombe transformed piscivore abundance") +
  geom_point() +
  geom_smooth(method = "loess")

p3 <- ggplot(data, aes(Year, piTrans, colour = Depth)) +
  theme(legend.position = "bottom") +
  labs(x = "Year", y = "Anscombe transformed piscivore abundance") +
  geom_point() +
  geom_smooth(method = "loess")

p4 <- ggplot(data, aes(Year, piTrans, colour = Exposure)) +
  theme(legend.position = "bottom") +
  labs(x = "Year", y = "Anscombe transformed piscivore abundance") +
  geom_point() +
  geom_smooth(method = "loess")
grid.arrange(p1, p2, p3, p4, ncol = 2, nrow = 2)
```

![](Piscivore_abundance_files/figure-gfm/unnamed-chunk-8-1.png)<!-- -->

It is unlikely that non-linear terms are required for precipitation or
sea-surface temperature.

``` r
p1 <- ggplot(data, aes(sst, piTrans, colour = Substrate)) +
  theme(legend.position = "bottom") +
  # scale_y_log10() +
  labs(x = "Monthly sea surface temperature (SST)",
       y = "Anscombe transformed piscivore abundance") +
  geom_point() +
  geom_smooth(method = "loess")

p2 <- ggplot(data, aes(Precipitation, piTrans, colour = Management)) +
  theme(legend.position = "bottom") +
  # scale_y_log10() +
  labs(x = "Monthly precipitation",
       y = "Anscombe transformed piscivore abundance") +
  geom_point() +
  geom_smooth(method = "loess")
grid.arrange(p1, p2, ncol = 2, nrow = 1)
```

![](Piscivore_abundance_files/figure-gfm/unnamed-chunk-9-1.png)<!-- -->

And there are no major correlations between the continuous predictors.

``` r
pairs(~ sst + Precipitation + Year, data = data, panel = panel.smooth)
```

![](Piscivore_abundance_files/figure-gfm/unnamed-chunk-10-1.png)<!-- -->

## Model fitting

We investigate the change in piscivore abundance using generalised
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
mod1 <- bam(pi ~ offset(logArea) +
              Management + Substrate + sst + Precipitation + Depth + Exposure +
              s(YearMonth, by = Management) + s(YearMonth, by = Substrate) +
              s(Month, bs = "cc", k = 12) + s(Sitenumber, bs = "re"),
            method = "ML", family = "poisson", data = data)
```

There is quite a lot of skew in the residuals at larger values, so it
might be better to use negative binomial errors.

``` r
par(mfrow = c(1, 2))
check_resid(mod1, split_pred = "Sitenumber", select = c(1, 2), ask = FALSE)
```

![](Piscivore_abundance_files/figure-gfm/unnamed-chunk-13-1.png)<!-- -->

``` r
mod1b <- bam(pi ~ offset(logArea) +
               Management + Substrate + sst + Precipitation + Depth + Exposure +
               s(YearMonth, by = Management) + s(YearMonth, by = Substrate) +
               s(Month, bs = "cc", k = 12) + s(Sitenumber, bs = "re"),
             method = "ML", family = "nb", data = data)
summary(mod1b)
```

    ## 
    ## Family: Negative Binomial(0.632) 
    ## Link function: log 
    ## 
    ## Formula:
    ## pi ~ offset(logArea) + Management + Substrate + sst + Precipitation + 
    ##     Depth + Exposure + s(YearMonth, by = Management) + s(YearMonth, 
    ##     by = Substrate) + s(Month, bs = "cc", k = 12) + s(Sitenumber, 
    ##     bs = "re")
    ## 
    ## Parametric coefficients:
    ##                         Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)           -5.774e+00  5.667e-01 -10.188  < 2e-16 ***
    ## Managementunprotected -8.076e-01  3.489e-01  -2.315  0.02067 *  
    ## SubstrateGranitic      2.705e-01  2.565e-01   1.054  0.29174    
    ## sst                    5.450e-02  1.835e-02   2.970  0.00299 ** 
    ## Precipitation         -8.127e-07  1.615e-06  -0.503  0.61477    
    ## DepthShallow          -3.531e-01  3.662e-02  -9.640  < 2e-16 ***
    ## ExposureOut            7.728e-01  3.763e-01   2.053  0.04007 *  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                       edf Ref.df      F p-value    
    ## s(YearMonth):Managementprotected    1.000  1.001  0.056 0.81415    
    ## s(YearMonth):Managementunprotected  4.674  5.679  2.037 0.06221 .  
    ## s(YearMonth):SubstrateCarbonate     1.000  1.001  1.633 0.20131    
    ## s(YearMonth):SubstrateGranitic      5.920  6.919  3.307 0.00139 ** 
    ## s(Month)                            1.094 10.000  0.316 0.10498    
    ## s(Sitenumber)                      19.390 20.000 40.255 < 2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Rank: 76/77
    ## R-sq.(adj) =  0.0795   Deviance explained =   20%
    ## -ML =  12118  Scale est. = 1         n = 6333

The residuals are better, but still a bit problematic - there is skew at
both large values and small values.

``` r
par(mfrow = c(1, 2))
check_resid(mod1b, split_pred = "Sitenumber", select = c(1, 2), ask = FALSE)
```

![](Piscivore_abundance_files/figure-gfm/unnamed-chunk-15-1.png)<!-- -->

We could also try a zero-inflated poisson as we have a lot of zeros in
the data. However, this will probably not rectify the issues

``` r
### proportion of zeros in the data
sum(data$pi == 0) / length(data$pi)
```

    ## [1] 0.377862

As suspected this doesn’t improve the model - in fact it makes it
significantly worse so we will stick with the model using negative
binomial errors

``` r
mod1c <- bam(pi ~ offset(logArea) +
               Management + Substrate + sst + Precipitation + Depth + Exposure +
               s(YearMonth, by = Management) + s(YearMonth, by = Substrate) +
               s(Month, bs = "cc", k = 12) + s(Sitenumber, bs = "re"),
             method = "ML", family = ziP(), data = data)

par(mfrow = c(1, 2))
check_resid(mod1c, split_pred = "Sitenumber", select = c(1, 2), ask = FALSE)
```

![](Piscivore_abundance_files/figure-gfm/unnamed-chunk-17-1.png)<!-- -->

There also seems to be a lot of autocorrelation that needs addressing.

``` r
acf_resid(mod1b)
```

![](Piscivore_abundance_files/figure-gfm/unnamed-chunk-18-1.png)<!-- -->

When using bam with generalised terms we can’t specify the rho value.
But we will try three potential AR terms, based on Month, Year, and
YearTime respectively

``` r
### 1. Month
dataAR <- start_event(data, column = "Month", event = c("Sitenumber"))
mod1AR1 <-  bam(pi ~ offset(logArea) +
                  Management + Substrate + sst + Precipitation + Depth + Exposure +
                  s(YearMonth, by = Management) + s(YearMonth, by = Substrate) +
                  s(Month, bs = "cc", k = 12) + s(Sitenumber, bs = "re"),
                method = "ML",  family = "nb",
                data = dataAR, AR.start = dataAR$start.event)

### 2. Year
dataAR <- start_event(data, column = "Year", event = c("Sitenumber"))
mod1AR2 <-  bam(pi ~ offset(logArea) +
                  Management + Substrate + sst + Precipitation + Depth + Exposure +
                  s(YearMonth, by = Management) + s(YearMonth, by = Substrate) +
                  s(Month, bs = "cc", k = 12) + s(Sitenumber, bs = "re"),
                method = "ML",  family = "nb",
                data = dataAR, AR.start = dataAR$start.event)

### 3. YearMonth
dataAR <- start_event(data, column = "YearMonth", event = c("Sitenumber"))
mod1AR3 <-  bam(pi ~ offset(logArea) +
                  Management + Substrate + sst + Precipitation + Depth + Exposure +
                  s(YearMonth, by = Management) + s(YearMonth, by = Substrate) +
                  s(Month, bs = "cc", k = 12) + s(Sitenumber, bs = "re"),
                method = "ML",  family = "nb",
                data = dataAR, AR.start = dataAR$start.event)
```

The ACF plots show that addressing the autocorrelation within month has
the largest effect, and is clearly an improvement. The autocorrelation
structure for year and time (YearMonth) clearly show the cyclical
autocorrelation in month.

``` r
par(mfrow = c(2, 2), mar = c(4, 4, 4, 1))
acf_resid(mod1b)
acf_resid(mod1AR1)
acf_resid(mod1AR2)
acf_resid(mod1AR3)
```

![](Piscivore_abundance_files/figure-gfm/unnamed-chunk-20-1.png)<!-- -->

And the same pattern in the pACF plots

``` r
par(mfrow = c(2, 2), mar = c(4, 4, 4, 1))
pacf(resid(mod1b)   , ylim = c(-0.03, 0.5), main = "pACF")
pacf(resid(mod1AR1), ylim = c(-0.03, 0.5), main = "pACF - Month")
pacf(resid(mod1AR2), ylim = c(-0.03, 0.5), main = "pACF - Year")
pacf(resid(mod1AR3), ylim = c(-0.03, 0.5), main = "pACF - YearMonth")
```

![](Piscivore_abundance_files/figure-gfm/unnamed-chunk-21-1.png)<!-- -->

The model diagnostics and the distribution of random intercepts

``` r
par(mfrow = c(2, 2))
check_resid(mod1AR1, split_pred = "Sitenumber", ask = FALSE, select = c(1, 2, 4))
plot(mod1AR1, select = 6)
```

![](Piscivore_abundance_files/figure-gfm/unnamed-chunk-22-1.png)<!-- -->

Now we can take a look at whether all the terms are necessary. First,
lets examine the interaction between time and management, which looks
borderline.

``` r
summary(mod1AR1)
```

    ## 
    ## Family: Negative Binomial(0.632) 
    ## Link function: log 
    ## 
    ## Formula:
    ## pi ~ offset(logArea) + Management + Substrate + sst + Precipitation + 
    ##     Depth + Exposure + s(YearMonth, by = Management) + s(YearMonth, 
    ##     by = Substrate) + s(Month, bs = "cc", k = 12) + s(Sitenumber, 
    ##     bs = "re")
    ## 
    ## Parametric coefficients:
    ##                         Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)           -5.774e+00  5.667e-01 -10.188  < 2e-16 ***
    ## Managementunprotected -8.076e-01  3.489e-01  -2.315  0.02067 *  
    ## SubstrateGranitic      2.705e-01  2.565e-01   1.054  0.29174    
    ## sst                    5.450e-02  1.835e-02   2.970  0.00299 ** 
    ## Precipitation         -8.127e-07  1.615e-06  -0.503  0.61477    
    ## DepthShallow          -3.531e-01  3.662e-02  -9.640  < 2e-16 ***
    ## ExposureOut            7.728e-01  3.763e-01   2.053  0.04007 *  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                       edf Ref.df      F p-value    
    ## s(YearMonth):Managementprotected    1.000  1.001  0.056 0.81415    
    ## s(YearMonth):Managementunprotected  4.674  5.679  2.037 0.06221 .  
    ## s(YearMonth):SubstrateCarbonate     1.000  1.001  1.633 0.20131    
    ## s(YearMonth):SubstrateGranitic      5.920  6.919  3.307 0.00139 ** 
    ## s(Month)                            1.094 10.000  0.316 0.10477    
    ## s(Sitenumber)                      19.390 20.000 40.255 < 2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Rank: 76/77
    ## R-sq.(adj) =  0.0795   Deviance explained =   20%
    ## -ML =  12118  Scale est. = 1         n = 6333

A clear improvement

``` r
mod2  <- update(mod1AR1, .~. -s(YearMonth, by = Management))
compareML(mod1AR1, mod2, print.output = TRUE, suggest.report = TRUE)
```

    ## mod1AR1: pi ~ offset(logArea) + Management + Substrate + sst + Precipitation + 
    ##     Depth + Exposure + s(YearMonth, by = Management) + s(YearMonth, 
    ##     by = Substrate) + s(Month, bs = "cc", k = 12) + s(Sitenumber, 
    ##     bs = "re")
    ## 
    ## mod2: pi ~ Management + Substrate + sst + Precipitation + Depth + Exposure + 
    ##     s(YearMonth, by = Substrate) + s(Month, bs = "cc", k = 12) + 
    ##     s(Sitenumber, bs = "re") + offset(logArea)
    ## 
    ## Model mod2 preferred: lower ML score (112.342), and lower df (4.000).
    ## -----
    ##     Model    Score Edf Difference    Df
    ## 1 mod1AR1 12117.57  17                 
    ## 2    mod2 12005.23  13   -112.342 4.000
    ## 
    ## AIC difference: -5.57, model mod1AR1 has lower AIC.

Precipitation also looks like it should be removed.

``` r
summary(mod2)
```

    ## 
    ## Family: Negative Binomial(0.629) 
    ## Link function: log 
    ## 
    ## Formula:
    ## pi ~ Management + Substrate + sst + Precipitation + Depth + Exposure + 
    ##     s(YearMonth, by = Substrate) + s(Month, bs = "cc", k = 12) + 
    ##     s(Sitenumber, bs = "re") + offset(logArea)
    ## 
    ## Parametric coefficients:
    ##                         Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)           -5.859e+00  5.599e-01 -10.464  < 2e-16 ***
    ## Managementunprotected -8.058e-01  3.479e-01  -2.316  0.02057 *  
    ## SubstrateGranitic      2.630e-01  2.558e-01   1.028  0.30399    
    ## sst                    5.719e-02  1.809e-02   3.161  0.00158 ** 
    ## Precipitation         -2.049e-07  1.599e-06  -0.128  0.89804    
    ## DepthShallow          -3.521e-01  3.666e-02  -9.605  < 2e-16 ***
    ## ExposureOut            7.762e-01  3.753e-01   2.069  0.03863 *  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                    edf Ref.df       F p-value    
    ## s(YearMonth):SubstrateCarbonate  1.001  1.001 272.389  <2e-16 ***
    ## s(YearMonth):SubstrateGranitic   7.179  8.188  18.587  <2e-16 ***
    ## s(Month)                         1.071 10.000   0.305   0.111    
    ## s(Sitenumber)                   19.386 20.000  39.908  <2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =  0.0791   Deviance explained = 19.7%
    ## -ML =  12005  Scale est. = 1         n = 6333

Again, including precipitation is not a significant improvement to
justify the extra Edf.

``` r
mod3  <- update(mod2, .~. -Precipitation)
compareML(mod2, mod3, print.output = TRUE, suggest.report = TRUE)
```

    ## mod2: pi ~ Management + Substrate + sst + Precipitation + Depth + Exposure + 
    ##     s(YearMonth, by = Substrate) + s(Month, bs = "cc", k = 12) + 
    ##     s(Sitenumber, bs = "re") + offset(logArea)
    ## 
    ## mod3: pi ~ Management + Substrate + sst + Depth + Exposure + s(YearMonth, 
    ##     by = Substrate) + s(Month, bs = "cc", k = 12) + s(Sitenumber, 
    ##     bs = "re") + offset(logArea)

    ## Warning in sprintf(" ", h1): one argument not used by format ' '

    ## 
    ## Report suggestion: The Chi-Square test on the ML scores indicates that model mod2 is [not significantly?] better than model mod3 (X2(1.00)=0.867, p>.1).
    ## -----
    ##   Model    Score Edf Difference    Df p.value Sig.
    ## 1  mod3 12006.10  12                              
    ## 2  mod2 12005.23  13      0.867 1.000   0.188     
    ## 
    ## AIC difference: 1.98, model mod3 has lower AIC.

    ## Warning in compareML(mod2, mod3, print.output = TRUE, suggest.report = TRUE): Only small difference in ML...

Thermal regime is borderline so we will examine it

``` r
summary(mod3)
```

    ## 
    ## Family: Negative Binomial(0.629) 
    ## Link function: log 
    ## 
    ## Formula:
    ## pi ~ Management + Substrate + sst + Depth + Exposure + s(YearMonth, 
    ##     by = Substrate) + s(Month, bs = "cc", k = 12) + s(Sitenumber, 
    ##     bs = "re") + offset(logArea)
    ## 
    ## Parametric coefficients:
    ##                       Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)           -5.82967    0.56055 -10.400   <2e-16 ***
    ## Managementunprotected -0.80566    0.34797  -2.315   0.0206 *  
    ## SubstrateGranitic      0.26300    0.25585   1.028   0.3040    
    ## sst                    0.05603    0.01794   3.123   0.0018 ** 
    ## DepthShallow          -0.35201    0.03666  -9.602   <2e-16 ***
    ## ExposureOut            0.77609    0.37534   2.068   0.0387 *  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                    edf Ref.df       F p-value    
    ## s(YearMonth):SubstrateCarbonate  1.001  1.001 278.435  <2e-16 ***
    ## s(YearMonth):SubstrateGranitic   7.184  8.191  19.112  <2e-16 ***
    ## s(Month)                         1.165 10.000   0.368  0.0985 .  
    ## s(Sitenumber)                   19.387 20.000  39.924  <2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =  0.0792   Deviance explained = 19.7%
    ## -ML =  12006  Scale est. = 1         n = 6333

No, it should be retained.

``` r
mod4  <- update(mod3, .~. -Exposure)
compareML(mod3, mod4, print.output = TRUE, suggest.report = TRUE)
```

    ## mod3: pi ~ Management + Substrate + sst + Depth + Exposure + s(YearMonth, 
    ##     by = Substrate) + s(Month, bs = "cc", k = 12) + s(Sitenumber, 
    ##     bs = "re") + offset(logArea)
    ## 
    ## mod4: pi ~ Management + Substrate + sst + Depth + s(YearMonth, by = Substrate) + 
    ##     s(Month, bs = "cc", k = 12) + s(Sitenumber, bs = "re") + 
    ##     offset(logArea)

    ## Warning in sprintf("***", h1): one argument not used by format '***'

    ## 
    ## Report suggestion: The Chi-Square test on the ML scores indicates that model mod3 is [significantly?] better than model mod4 (X2(1.00)=9.527, p<.001).
    ## -----
    ##   Model    Score Edf Difference    Df   p.value Sig.
    ## 1  mod4 12015.62  11                                
    ## 2  mod3 12006.10  12      9.527 1.000 1.271e-05  ***
    ## 
    ## AIC difference: 0.09, model mod4 has lower AIC.

This looks about as far as we can take it. However, we should be wary of
interpreting these results based on the model diagnostics, particularly
the higher and lower values.

``` r
par(mfrow = c(2, 2))
diagnostics(mod3, ask = FALSE, print.summary = FALSE, plot = c(1, 3, 4))
pacf(resid(mod3), ylim = c(-0.03, 0.15), main = "pACF")
```

![](Piscivore_abundance_files/figure-gfm/unnamed-chunk-29-1.png)<!-- -->

And a look at the partial effects of all remaining model terms

``` r
plot(mod3, pages = 1, all.terms = TRUE, shade = TRUE)
```

![](Piscivore_abundance_files/figure-gfm/unnamed-chunk-30-1.png)<!-- -->

### Check results with subsampled data

Finally, rebuild the model using only the subsampled data.

``` r
dataARsubset <- start_event(dataSubset, column = "Month", event = c("Sitenumber"))
dataARsubset$YearMonth <- (((dataARsubset$Year - 2005) * 12) + dataARsubset$Month) - 9
dataARsubset$logArea <- log(dataARsubset$Surveyarea)
mod3sub <- bam(pi ~ offset(logArea) + Management + Substrate + sst + Depth + Exposure + 
                 s(YearMonth, by = Substrate) + s(Month, bs = "cc", k = 12) + 
                 s(Sitenumber, bs = "re"), method = "ML", family = "nb", 
               data = dataARsubset,  AR.start = dataARsubset$start.event)
```

    ## Warning: contrasts dropped from factor Sitenumber due to missing levels

``` r
summary(mod3sub)
```

    ## 
    ## Family: Negative Binomial(0.664) 
    ## Link function: log 
    ## 
    ## Formula:
    ## pi ~ offset(logArea) + Management + Substrate + sst + Depth + 
    ##     Exposure + s(YearMonth, by = Substrate) + s(Month, bs = "cc", 
    ##     k = 12) + s(Sitenumber, bs = "re")
    ## 
    ## Parametric coefficients:
    ##                       Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)           -6.19495    1.38095  -4.486 7.58e-06 ***
    ## Managementunprotected -1.01807    0.30686  -3.318 0.000920 ***
    ## SubstrateGranitic     -1.00339    0.48595  -2.065 0.039043 *  
    ## sst                    0.07482    0.04771   1.568 0.116918    
    ## DepthShallow          -0.28258    0.05749  -4.915 9.44e-07 ***
    ## ExposureOut            1.83368    0.53173   3.449 0.000573 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                   edf Ref.df     F  p-value    
    ## s(YearMonth):SubstrateCarbonate 4.534  5.564 15.82  < 2e-16 ***
    ## s(YearMonth):SubstrateGranitic  1.001  1.001 77.07  < 2e-16 ***
    ## s(Month)                        8.201 10.000  4.92 0.000199 ***
    ## s(Sitenumber)                   5.699  6.000 32.30  < 2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =  0.0541   Deviance explained = 23.7%
    ## -ML = 4681.2  Scale est. = 1         n = 2590

The results of the model are very similar to that using the full data
set, suggesting the full model is robust to it’s unbalanced design.

## Plot the response curves

These are the summed effects (excluding the random effects). There is
clearly a strong effect of management, but although depth was
significant the effect size is very small.

``` r
ddPisc <- expand.grid(YearMonth = seq(1, max(data$YearMonth), 1),
                  Month = 6,
                  sst = mean(data$sst),
                  Management = c("protected", "unprotected"),
                  Depth = c("Deep", "Shallow"),
                  Exposure = c("Bay", "Out"),
                  Substrate = c("Carbonate", "Granitic"),
                  Sitenumber = 23,
                  logArea = mean(data$logArea))
pred <- predict(mod3, newdata = ddPisc, se = TRUE, terms = NULL, type = "response",
                 exclude = "s(Sitenumber)")
ddPisc$pred <- pred$fit
ddPisc$ll   <- pred$fit - pred$se.fit
ddPisc$ul   <- pred$fit + pred$se.fit

### raw means
means <- data %>%
  group_by(Management, Substrate, Exposure, Depth, Year) %>%
  summarise(mean = mean(pi), se = sd(pi) / length(pi))
```

    ## `summarise()` has grouped output by 'Management', 'Substrate', 'Exposure', 'Depth'. You can override using the `.groups` argument.

``` r
means$YearMonth <- ((means$Year - 2004) * 11) - 6

### plot
p <- ggplot() +
  theme(panel.grid = element_blank(),
        panel.background = element_rect(fill = NA, colour = "black"),
        axis.text.x = element_text(angle = 90, hjust = 0.1),
        legend.position = "bottom") +
  facet_grid(Substrate ~ Depth * Exposure) +
  scale_x_continuous(breaks = seq(4, 158, 12), labels = 2006:2018) +
  labs(x = "Year", y = "Fitted piscivore abundance") +
  geom_ribbon(data = ddPisc,
              aes(YearMonth, pred, ymin = ll, ymax = ul,
                  group = Management, colour = Management),
              alpha = 0.25, colour = NA) +
  geom_line(data = ddPisc,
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

![](Piscivore_abundance_files/figure-gfm/unnamed-chunk-32-1.png)<!-- -->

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
