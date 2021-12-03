
# **Supplementary material - Analysis for herbivore abundance**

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

First we will read in and explore the data. Then changes in herbivore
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
              select = c("hb", "Surveyarea", "Sitenumber", "Year", "Month", "Substrate",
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
    ##  $ hb           : int  33 10 11 5 16 17 80 80 60 33 ...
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

-   hb = abundance of Herbivores;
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

![](Herbivore_abundance_files/figure-gfm/unnamed-chunk-3-1.png)<!-- -->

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

![](Herbivore_abundance_files/figure-gfm/unnamed-chunk-4-1.png)<!-- -->

### Examination of variables

There is one extreme outlier value in precipitation that needs to be
removed and clearly the abundance data will need poisson errors and
potentially also need transforming. We can use the anscombe
transformation for visualisation (2 \* sqrt(x + (3 / 8))),

``` r
data$hbTrans <- 2 * sqrt(data$hb + (3 / 8))
  
par(mfrow = c(2, 2), mar = c(4, 4, 1, 1))
hist(data$hb, main = NULL, xlab = "Log Herbivore abundance")
hist(data$hbTrans, main = NULL, xlab = "Herbivore abundance (Anscombe-transformed)")
hist(data$sst, main = NULL, xlab = "Monthly sea surface temperature (SST)")
hist(data$Precipitation, main = NULL, xlab = "Monthly precipitation")
```

![](Herbivore_abundance_files/figure-gfm/unnamed-chunk-5-1.png)<!-- -->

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
p1 <- ggplot(data, aes(Year, hb, colour = Substrate)) +
  theme(legend.position = "bottom") +
  labs(x = "Year", y = "Herbivore abundance") +
  geom_point() +
  geom_smooth(method = "loess")

p2 <- ggplot(data, aes(Year, hb, colour = Management)) +
  theme(legend.position = "bottom") +
  labs(x = "Year", y = "Herbivore abundance") +
  geom_point() +
  geom_smooth(method = "loess")

p3 <- ggplot(data, aes(Year, hb, colour = Depth)) +
  theme(legend.position = "bottom") +
  labs(x = "Year", y = "Herbivore abundance") +
  geom_point() +
  geom_smooth(method = "loess")

p4 <- ggplot(data, aes(Year, hb, colour = Exposure)) +
  theme(legend.position = "bottom") +
  labs(x = "Year", y = "Herbivore abundance") +
  geom_point() +
  geom_smooth(method = "loess")
grid.arrange(p1, p2, p3, p4, ncol = 2, nrow = 2)
```

![](Herbivore_abundance_files/figure-gfm/unnamed-chunk-8-1.png)<!-- -->

It is unlikely that non-linear terms are required for precipitation or
sea-surface temperature.

``` r
p1 <- ggplot(data, aes(sst, hb, colour = Substrate)) +
  theme(legend.position = "bottom") +
  labs(x = "Monthly sea surface temperature (SST)", y = "Herbivore abundance") +
  geom_point() +
  geom_smooth(method = "loess")

p2 <- ggplot(data, aes(Precipitation, hb, colour = Management)) +
  theme(legend.position = "bottom") +
  labs(x = "Monthly precipitation", y = "Herbivore abundance") +
  geom_point() +
  geom_smooth(method = "loess")
grid.arrange(p1, p2, ncol = 2, nrow = 1)
```

![](Herbivore_abundance_files/figure-gfm/unnamed-chunk-9-1.png)<!-- -->

And there are no major correlations between the continuous predictors.

``` r
pairs(~ sst + Precipitation + Year, data = data, panel = panel.smooth)
```

![](Herbivore_abundance_files/figure-gfm/unnamed-chunk-10-1.png)<!-- -->

## Model fitting

We investigate the change in Herbivore abundance using generalised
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
mod1 <- bam(hb ~ offset(logArea) +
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

![](Herbivore_abundance_files/figure-gfm/unnamed-chunk-13-1.png)<!-- -->

THe model using negative binomial errors.

``` r
mod1b <- bam(hb ~ offset(logArea) +
               Management + Substrate + sst + Precipitation + Depth + Exposure +
               s(YearMonth, by = Management) + s(YearMonth, by = Substrate) +
               s(Month, bs = "cc", k = 12) + s(Sitenumber, bs = "re"), 
             method = "ML", family = "nb", data = data)
```

These look slightly better

``` r
par(mfrow = c(1, 2))
check_resid(mod1b, split_pred = "Sitenumber", select = c(1, 2), ask = FALSE)
```

![](Herbivore_abundance_files/figure-gfm/unnamed-chunk-15-1.png)<!-- -->

There also seems to be a lot of autocorrelation that needs addressing.

``` r
acf_resid(mod1b)
```

![](Herbivore_abundance_files/figure-gfm/unnamed-chunk-16-1.png)<!-- -->

When using bam with generalised terms we can’t specify the rho value.
But we will try three potential AR terms, based on Month, Year, and
YearTime respectively

``` r
### 1. Month
dataAR <- start_event(data, column = "Month", event = c("Sitenumber"))
mod1AR1 <-  bam(hb ~ offset(logArea) +
                  Management + Substrate + sst + Precipitation + Depth + Exposure +
                  s(YearMonth, by = Management) + s(YearMonth, by = Substrate) +
                  s(Month, bs = "cc", k = 12) + s(Sitenumber, bs = "re"),
                method = "ML", family = "nb", data = dataAR,
                AR.start = dataAR$start.event)

### 2. Year
dataAR <- start_event(data, column = "Year", event = c("Sitenumber"))
mod1AR2 <-  bam(hb ~ offset(logArea) +
                  Management + Substrate + sst + Precipitation + Depth + Exposure +
                  s(YearMonth, by = Management) + s(YearMonth, by = Substrate) +
                  s(Month, bs = "cc", k = 12) + s(Sitenumber, bs = "re"),
                method = "ML", family = "nb", data = dataAR,
                AR.start = dataAR$start.event)

### 3. YearMonth
dataAR <- start_event(data, column = "YearMonth", event = c("Sitenumber"))
mod1AR3 <-  bam(hb ~ offset(logArea) +
                  Management + Substrate + sst + Precipitation + Depth + Exposure +
                  s(YearMonth, by = Management) + s(YearMonth, by = Substrate) +
                  s(Month, bs = "cc", k = 12) + s(Sitenumber, bs = "re"),
                method = "ML", family = "nb", data = dataAR,
                AR.start = dataAR$start.event)
```

The ACF plots.

``` r
par(mfrow = c(2, 2), mar = c(4, 4, 4, 1))
acf_resid(mod1b)
acf_resid(mod1AR1)
acf_resid(mod1AR2)
acf_resid(mod1AR3)
```

![](Herbivore_abundance_files/figure-gfm/unnamed-chunk-18-1.png)<!-- -->

The pACF plots show that addressing the autocorrelation across month or
time (YearMonth) gives perhaps the best results. We will use month to be
consistent with the other fish groups

``` r
par(mfrow = c(2, 2), mar = c(4, 4, 4, 1))
pacf(resid(mod1b)   , ylim = c(-0.05, 0.3), main = "pACF")
pacf(resid(mod1AR1), ylim = c(-0.05, 0.3), main = "pACF - Month")
pacf(resid(mod1AR2), ylim = c(-0.05, 0.3), main = "pACF - Year")
pacf(resid(mod1AR3), ylim = c(-0.05, 0.3), main = "pACF - YearMonth")
```

![](Herbivore_abundance_files/figure-gfm/unnamed-chunk-19-1.png)<!-- -->

The model diagnostics and the distribution of random intercepts

``` r
par(mfrow = c(2, 2))
check_resid(mod1AR1, split_pred = "Sitenumber", ask = FALSE, select = c(1, 2, 4))
plot(mod1AR1, select = 6)
```

![](Herbivore_abundance_files/figure-gfm/unnamed-chunk-20-1.png)<!-- -->

Now we can take a look at whether all the terms are necessary.

``` r
summary(mod1AR1)
```

    ## 
    ## Family: Negative Binomial(3.376) 
    ## Link function: log 
    ## 
    ## Formula:
    ## hb ~ offset(logArea) + Management + Substrate + sst + Precipitation + 
    ##     Depth + Exposure + s(YearMonth, by = Management) + s(YearMonth, 
    ##     by = Substrate) + s(Month, bs = "cc", k = 12) + s(Sitenumber, 
    ##     bs = "re")
    ## 
    ## Parametric coefficients:
    ##                         Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)           -1.835e+00  3.710e-01  -4.945 7.81e-07 ***
    ## Managementunprotected -2.026e-01  1.469e-01  -1.379    0.168    
    ## SubstrateGranitic      1.412e-01  1.080e-01   1.307    0.191    
    ## sst                    2.600e-03  1.262e-02   0.206    0.837    
    ## Precipitation         -1.159e-06  7.257e-07  -1.597    0.110    
    ## DepthShallow           2.572e-01  1.452e-02  17.713  < 2e-16 ***
    ## ExposureOut            8.246e-02  1.583e-01   0.521    0.602    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                       edf Ref.df      F p-value    
    ## s(YearMonth):Managementprotected    5.807  6.898 31.535  <2e-16 ***
    ## s(YearMonth):Managementunprotected  7.492  8.422 28.316  <2e-16 ***
    ## s(YearMonth):SubstrateCarbonate     1.001  1.003  4.603  0.0320 *  
    ## s(YearMonth):SubstrateGranitic      1.002  1.004  3.821  0.0508 .  
    ## s(Month)                            8.195 10.000 11.460  <2e-16 ***
    ## s(Sitenumber)                      19.450 20.000 46.793  <2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Rank: 76/77
    ## R-sq.(adj) =   0.33   Deviance explained = 27.6%
    ## -ML = 9365.1  Scale est. = 1         n = 6333

First, lets investigate the interaction between time and substrate,
which looks variable as to it’s importance (note as we have an AR1 model
using AIC is unreliable).

``` r
mod2  <- update(mod1AR1, .~. -s(YearMonth, by = Substrate))
compareML(mod1AR1, mod2, print.output = TRUE, suggest.report = TRUE)
```

    ## mod1AR1: hb ~ offset(logArea) + Management + Substrate + sst + Precipitation + 
    ##     Depth + Exposure + s(YearMonth, by = Management) + s(YearMonth, 
    ##     by = Substrate) + s(Month, bs = "cc", k = 12) + s(Sitenumber, 
    ##     bs = "re")
    ## 
    ## mod2: hb ~ Management + Substrate + sst + Precipitation + Depth + Exposure + 
    ##     s(YearMonth, by = Management) + s(Month, bs = "cc", k = 12) + 
    ##     s(Sitenumber, bs = "re") + offset(logArea)
    ## 
    ## Model mod2 preferred: lower ML score (6.119), and lower df (4.000).
    ## -----
    ##     Model    Score Edf Difference    Df
    ## 1 mod1AR1 9365.135  17                 
    ## 2    mod2 9359.016  13     -6.119 4.000
    ## 
    ## AIC difference: -4.45, model mod1AR1 has lower AIC.

Yes, the interaction term should be removed.

``` r
summary(mod2)
```

    ## 
    ## Family: Negative Binomial(3.373) 
    ## Link function: log 
    ## 
    ## Formula:
    ## hb ~ Management + Substrate + sst + Precipitation + Depth + Exposure + 
    ##     s(YearMonth, by = Management) + s(Month, bs = "cc", k = 12) + 
    ##     s(Sitenumber, bs = "re") + offset(logArea)
    ## 
    ## Parametric coefficients:
    ##                         Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)           -1.796e+00  3.715e-01  -4.836 1.36e-06 ***
    ## Managementunprotected -2.044e-01  1.466e-01  -1.394    0.163    
    ## SubstrateGranitic      1.397e-01  1.078e-01   1.296    0.195    
    ## sst                    1.323e-03  1.264e-02   0.105    0.917    
    ## Precipitation         -1.117e-06  7.269e-07  -1.537    0.124    
    ## DepthShallow           2.568e-01  1.453e-02  17.676  < 2e-16 ***
    ## ExposureOut            8.269e-02  1.579e-01   0.524    0.601    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                       edf Ref.df     F p-value    
    ## s(YearMonth):Managementprotected    6.821  7.910 54.27  <2e-16 ***
    ## s(YearMonth):Managementunprotected  7.512  8.436 65.50  <2e-16 ***
    ## s(Month)                            8.309 10.000 12.98  <2e-16 ***
    ## s(Sitenumber)                      19.448 20.000 46.57  <2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =  0.328   Deviance explained = 27.6%
    ## -ML =   9359  Scale est. = 1         n = 6333

It looks like there is little support for retaining Thermal regime -
mod2 is not a significant improvement to justify the extra Edf.

``` r
mod3  <- update(mod2, .~. -Exposure)
compareML(mod2, mod3, print.output = TRUE, suggest.report = TRUE)
```

    ## mod2: hb ~ Management + Substrate + sst + Precipitation + Depth + Exposure + 
    ##     s(YearMonth, by = Management) + s(Month, bs = "cc", k = 12) + 
    ##     s(Sitenumber, bs = "re") + offset(logArea)
    ## 
    ## mod3: hb ~ Management + Substrate + sst + Precipitation + Depth + s(YearMonth, 
    ##     by = Management) + s(Month, bs = "cc", k = 12) + s(Sitenumber, 
    ##     bs = "re") + offset(logArea)

    ## Warning in sprintf(" ", h1): one argument not used by format ' '

    ## 
    ## Report suggestion: The Chi-Square test on the ML scores indicates that model mod2 is [not significantly?] better than model mod3 (X2(1.00)=0.158, p>.1).
    ## -----
    ##   Model    Score Edf Difference    Df p.value Sig.
    ## 1  mod3 9359.174  12                              
    ## 2  mod2 9359.016  13      0.158 1.000   0.574     
    ## 
    ## AIC difference: 0.05, model mod3 has lower AIC.

    ## Warning in compareML(mod2, mod3, print.output = TRUE, suggest.report = TRUE): Only small difference in ML...

SST also looks like it should be removed.

``` r
summary(mod3)
```

    ## 
    ## Family: Negative Binomial(3.373) 
    ## Link function: log 
    ## 
    ## Formula:
    ## hb ~ Management + Substrate + sst + Precipitation + Depth + s(YearMonth, 
    ##     by = Management) + s(Month, bs = "cc", k = 12) + s(Sitenumber, 
    ##     bs = "re") + offset(logArea)
    ## 
    ## Parametric coefficients:
    ##                         Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)           -1.792e+00  3.715e-01  -4.825 1.44e-06 ***
    ## Managementunprotected -1.524e-01  1.085e-01  -1.405   0.1601    
    ## SubstrateGranitic      1.676e-01  9.432e-02   1.777   0.0757 .  
    ## sst                    1.342e-03  1.264e-02   0.106   0.9154    
    ## Precipitation         -1.117e-06  7.269e-07  -1.537   0.1243    
    ## DepthShallow           2.568e-01  1.453e-02  17.677  < 2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                       edf Ref.df     F p-value    
    ## s(YearMonth):Managementprotected    6.821  7.911 54.26  <2e-16 ***
    ## s(YearMonth):Managementunprotected  7.512  8.435 65.51  <2e-16 ***
    ## s(Month)                            8.310 10.000 13.13  <2e-16 ***
    ## s(Sitenumber)                      20.430 21.000 44.86  <2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =  0.328   Deviance explained = 27.6%
    ## -ML = 9359.2  Scale est. = 1         n = 6333

Again, including sst is not a significant improvement to justify the
extra Edf.

``` r
mod4  <- update(mod3, .~. -sst)
compareML(mod3, mod4, print.output = TRUE, suggest.report = TRUE)
```

    ## mod3: hb ~ Management + Substrate + sst + Precipitation + Depth + s(YearMonth, 
    ##     by = Management) + s(Month, bs = "cc", k = 12) + s(Sitenumber, 
    ##     bs = "re") + offset(logArea)
    ## 
    ## mod4: hb ~ Management + Substrate + Precipitation + Depth + s(YearMonth, 
    ##     by = Management) + s(Month, bs = "cc", k = 12) + s(Sitenumber, 
    ##     bs = "re") + offset(logArea)
    ## 
    ## Model mod4 preferred: lower ML score (0.009), and lower df (1.000).
    ## -----
    ##   Model    Score Edf Difference    Df
    ## 1  mod3 9359.174  12                 
    ## 2  mod4 9359.165  11     -0.009 1.000
    ## 
    ## AIC difference: 2.04, model mod4 has lower AIC.

    ## Warning in compareML(mod3, mod4, print.output = TRUE, suggest.report = TRUE): Only small difference in ML...

We could also investigate the removal of precipitation

``` r
summary(mod4)
```

    ## 
    ## Family: Negative Binomial(3.373) 
    ## Link function: log 
    ## 
    ## Formula:
    ## hb ~ Management + Substrate + Precipitation + Depth + s(YearMonth, 
    ##     by = Management) + s(Month, bs = "cc", k = 12) + s(Sitenumber, 
    ##     bs = "re") + offset(logArea)
    ## 
    ## Parametric coefficients:
    ##                         Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)           -1.754e+00  9.762e-02 -17.971   <2e-16 ***
    ## Managementunprotected -1.524e-01  1.085e-01  -1.404   0.1603    
    ## SubstrateGranitic      1.676e-01  9.432e-02   1.777   0.0757 .  
    ## Precipitation         -1.101e-06  7.142e-07  -1.542   0.1232    
    ## DepthShallow           2.568e-01  1.453e-02  17.678   <2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                       edf Ref.df     F p-value    
    ## s(YearMonth):Managementprotected    6.823  7.912 54.59  <2e-16 ***
    ## s(YearMonth):Managementunprotected  7.518  8.439 65.55  <2e-16 ***
    ## s(Month)                            8.348 10.000 26.87  <2e-16 ***
    ## s(Sitenumber)                      20.431 21.000 44.88  <2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =  0.328   Deviance explained = 27.6%
    ## -ML = 9359.2  Scale est. = 1         n = 6333

No, the model with precipitation is significantly better.

``` r
mod5  <- update(mod4, .~. -Precipitation)
compareML(mod4, mod5, print.output = TRUE, suggest.report = TRUE)
```

    ## mod4: hb ~ Management + Substrate + Precipitation + Depth + s(YearMonth, 
    ##     by = Management) + s(Month, bs = "cc", k = 12) + s(Sitenumber, 
    ##     bs = "re") + offset(logArea)
    ## 
    ## mod5: hb ~ Management + Substrate + Depth + s(YearMonth, by = Management) + 
    ##     s(Month, bs = "cc", k = 12) + s(Sitenumber, bs = "re") + 
    ##     offset(logArea)

    ## Warning in sprintf("** ", h1): one argument not used by format '** '

    ## 
    ## Report suggestion: The Chi-Square test on the ML scores indicates that model mod4 is [significantly?] better than model mod5 (X2(1.00)=4.079, p<.01).
    ## -----
    ##   Model    Score Edf Difference    Df p.value Sig.
    ## 1  mod5 9363.244  10                              
    ## 2  mod4 9359.165  11      4.079 1.000   0.004  ** 
    ## 
    ## AIC difference: 0.01, model mod5 has lower AIC.

    ## Warning in compareML(mod4, mod5, print.output = TRUE, suggest.report = TRUE): Only small difference in ML...

What about substrate? It looks like substrate should also be removed.

``` r
mod6  <- update(mod4, .~. -Substrate)
compareML(mod4, mod6, print.output = TRUE, suggest.report = TRUE)
```

    ## mod4: hb ~ Management + Substrate + Precipitation + Depth + s(YearMonth, 
    ##     by = Management) + s(Month, bs = "cc", k = 12) + s(Sitenumber, 
    ##     bs = "re") + offset(logArea)
    ## 
    ## mod6: hb ~ Management + Precipitation + Depth + s(YearMonth, by = Management) + 
    ##     s(Month, bs = "cc", k = 12) + s(Sitenumber, bs = "re") + 
    ##     offset(logArea)

    ## Warning in sprintf(" ", h1): one argument not used by format ' '

    ## 
    ## Report suggestion: The Chi-Square test on the ML scores indicates that model mod4 is [not significantly?] better than model mod6 (X2(1.00)=0.385, p>.1).
    ## -----
    ##   Model    Score Edf Difference    Df p.value Sig.
    ## 1  mod6 9359.551  10                              
    ## 2  mod4 9359.165  11      0.385 1.000   0.380     
    ## 
    ## AIC difference: 0.01, model mod6 has lower AIC.

    ## Warning in compareML(mod4, mod6, print.output = TRUE, suggest.report = TRUE): Only small difference in ML...

The final model.

``` r
summary(mod6)
```

    ## 
    ## Family: Negative Binomial(3.373) 
    ## Link function: log 
    ## 
    ## Formula:
    ## hb ~ Management + Precipitation + Depth + s(YearMonth, by = Management) + 
    ##     s(Month, bs = "cc", k = 12) + s(Sitenumber, bs = "re") + 
    ##     offset(logArea)
    ## 
    ## Parametric coefficients:
    ##                         Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)           -1.699e+00  9.815e-02 -17.305   <2e-16 ***
    ## Managementunprotected -1.060e-01  1.120e-01  -0.946    0.344    
    ## Precipitation         -1.090e-06  7.143e-07  -1.527    0.127    
    ## DepthShallow           2.567e-01  1.453e-02  17.671   <2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                       edf Ref.df     F p-value    
    ## s(YearMonth):Managementprotected    6.821  7.910 54.55  <2e-16 ***
    ## s(YearMonth):Managementunprotected  7.519  8.439 65.48  <2e-16 ***
    ## s(Month)                            8.351 10.000 29.04  <2e-16 ***
    ## s(Sitenumber)                      21.474 22.000 47.82  <2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =  0.328   Deviance explained = 27.6%
    ## -ML = 9359.6  Scale est. = 1         n = 6333

``` r
par(mfrow = c(2, 2))
diagnostics(mod6, ask = FALSE, print.summary = FALSE, plot = c(1, 3, 4))
pacf(resid(mod6), ylim = c(-0.05, 0.3), main = "pACF")
```

![](Herbivore_abundance_files/figure-gfm/unnamed-chunk-31-1.png)<!-- -->

And a look at the partial effects of all remaining model terms

``` r
plot(mod6, pages = 1, all.terms = TRUE, shade = TRUE)
```

![](Herbivore_abundance_files/figure-gfm/unnamed-chunk-32-1.png)<!-- -->

### Check results with subsampled data

Finally, rebuild the model using only the subsampled data.

``` r
dataSubset$YearMonth <- (((dataSubset$Year - 2005) * 12) + dataSubset$Month) - 9
dataSubset$logArea <- log(dataSubset$Surveyarea)
dataARsubset <- start_event(dataSubset, column = "Month", event = c("Sitenumber"))
mod6sub <- bam(hb ~ offset(logArea) + Management + Precipitation + Depth +
                 s(YearMonth, by = Management) +
                 s(Month, bs = "cc", k = 12) + s(Sitenumber, bs = "re"),
               method = "ML", family = "nb", data = dataARsubset,
               AR.start = dataARsubset$start.event)
```

    ## Warning: contrasts dropped from factor Sitenumber due to missing levels

``` r
summary(mod6sub)
```

    ## 
    ## Family: Negative Binomial(3.341) 
    ## Link function: log 
    ## 
    ## Formula:
    ## hb ~ offset(logArea) + Management + Precipitation + Depth + s(YearMonth, 
    ##     by = Management) + s(Month, bs = "cc", k = 12) + s(Sitenumber, 
    ##     bs = "re")
    ## 
    ## Parametric coefficients:
    ##                         Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)           -1.763e+00  1.015e-01 -17.372   <2e-16 ***
    ## Managementunprotected -1.304e-01  1.428e-01  -0.913    0.361    
    ## Precipitation         -7.707e-08  6.021e-08  -1.280    0.201    
    ## DepthShallow           2.975e-01  2.280e-02  13.049   <2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                      edf Ref.df     F p-value    
    ## s(YearMonth):Managementprotected   6.711  7.806 41.12 < 2e-16 ***
    ## s(YearMonth):Managementunprotected 6.628  7.715 22.64 < 2e-16 ***
    ## s(Month)                           3.509 10.000  2.86 0.00273 ** 
    ## s(Sitenumber)                      7.777  8.000 48.33 < 2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =  0.342   Deviance explained = 28.7%
    ## -ML = 3841.3  Scale est. = 1         n = 2590

The results of the model are very similar to that using the full data
set, except for the interaction between time and management, suggesting
the full model is robust to it’s unbalanced design.

## Plot the response curves

These are the summed effects (excluding the random effects). There is
clearly a strong effect of management, but although depth was
significant the effect size is very small.

``` r
ddHerb <- expand.grid(YearMonth = seq(1, max(data$YearMonth), 1),
                  Month = 6,
                  Precipitation = mean(data$Precipitation),
                  Management = c("protected", "unprotected"),
                  Depth = c("Deep", "Shallow"),
                  Sitenumber = 23,
                  logArea = mean(data$logArea))
pred <- predict(mod6, newdata = ddHerb, se = TRUE, terms = NULL, type = "response",
                 exclude = "s(Sitenumber)")
ddHerb$pred <- pred$fit
ddHerb$ll   <- pred$fit - pred$se.fit
ddHerb$ul   <- pred$fit + pred$se.fit

### raw means
means <- data %>%
  group_by(Management, Depth, Year) %>%
  summarise(mean = mean(hb), se = sd(hb) / length(hb))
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
  facet_grid(~ Depth) +
  scale_x_continuous(breaks = seq(4, 158, 12), labels = 2006:2018) +
  labs(x = "Year", y = "Fitted Herbivore abundance") +
  geom_ribbon(data = ddHerb,
              aes(YearMonth, pred, ymin = ll, ymax = ul,
                  group = Management, colour = Management),
              alpha = 0.25, colour = NA) +
  geom_line(data = ddHerb,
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

![](Herbivore_abundance_files/figure-gfm/unnamed-chunk-34-1.png)<!-- -->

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
