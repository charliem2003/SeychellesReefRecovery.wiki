
# **Supplementary material - Analysis for proportion total coral cover**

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

First we will read in and explore the data. Then changes in proportion
total coral cover will be modelled using generalised additive
mixed-effects models with binomial errors, accounting for the spatial
structure of sites in the random effects.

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
data <- fread("LITdata_TP.csv",
              select = c("Total.coral.cover", "Sitenumber", "Year", "Month", "Substrate",
                         "Management", "Thermal_regime", "Depth", "sst", "rain",
                         "long", "lat"),
              colClasses = list("factor" = c("Sitenumber", "Substrate", "Management",
                                             "Thermal_regime", "Depth"),
                                "numeric" = c("Total.coral.cover", "Year", "Month", "sst",
                                              "rain", "long", "lat")))
data <- dplyr::rename(data, Exposure = Thermal_regime, Precipitation = rain)
str(data)
```

    ## Classes 'data.table' and 'data.frame':   1826 obs. of  12 variables:
    ##  $ Total.coral.cover: num  0.28 0.23 0.22 0.02 0.12 0.06 0.17 0.37 0.31 0.59 ...
    ##  $ Sitenumber       : Factor w/ 24 levels "1","10","11",..: 23 23 23 23 23 24 24 23 23 23 ...
    ##  $ Year             : num  2008 2008 2008 2008 2008 ...
    ##  $ Month            : num  5 5 5 5 5 5 5 5 5 5 ...
    ##  $ Substrate        : Factor w/ 2 levels "Carbonate","Granitic": 2 2 2 2 2 1 1 2 2 2 ...
    ##  $ Management       : Factor w/ 2 levels "Protected","Unprotected": 2 2 2 2 2 2 2 2 2 2 ...
    ##  $ Exposure         : Factor w/ 2 levels "Bay","Out": 2 2 2 2 2 1 1 2 2 2 ...
    ##  $ Depth            : Factor w/ 3 levels "","Deep","Shallow": 2 3 2 2 3 2 3 2 2 2 ...
    ##  $ sst              : num  28.5 28.5 28.5 28.5 28.5 ...
    ##  $ Precipitation    : num  14767 14767 14767 14767 14767 ...
    ##  $ long             : num  55.4 55.4 55.4 55.4 55.4 ...
    ##  $ lat              : num  -4.62 -4.62 -4.62 -4.62 -4.62 ...
    ##  - attr(*, ".internal.selfref")=<externalptr>

We have:

-   Total.coral.cover = proportion of coral cover;
-   Sitenumber = identity of site - this will be treated a random
    effect;
-   Year = samples span from 2005-2018;
-   Month = numeric for month;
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

![](Total_coral_cover_files/figure-gfm/unnamed-chunk-3-1.png)<!-- -->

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

![](Total_coral_cover_files/figure-gfm/unnamed-chunk-4-1.png)<!-- -->

### Examination of variables

There is one extreme outlier value in precipitation that needs to be
removed

``` r
par(mfrow = c(3, 1), mar = c(4, 4, 1, 1))
hist(data$Total.coral.cover, main = NULL, xlab = "Total coral cover")
hist(data$sst, main = NULL, xlab = "Monthly sea surface temperature (SST)")
hist(data$Precipitation, main = NULL, xlab = "Monthly precipitation")
```

![](Total_coral_cover_files/figure-gfm/unnamed-chunk-5-1.png)<!-- -->

This is confirmed by the grubb’s outlier test and the value must be
removed to enable model fitting, where as there are no major issues with
the monthly sea surface temperature (SST) or total coral cover data

``` r
### coral cover
grubbs.test(data$Total.coral.cover)
## 
##  Grubbs test for one outlier
## 
## data:  data$Total.coral.cover
## G = 3.07131, U = 0.99483, p-value = 1
## alternative hypothesis: highest value 0.82 is an outlier

### SST
grubbs.test(data$sst)
## 
##  Grubbs test for one outlier
## 
## data:  data$sst
## G = 3.71850, U = 0.99242, p-value = 0.1783
## alternative hypothesis: lowest value 25.62999916 is an outlier

### Precipitation
grubbs.test(data$Precipitation)
## 
##  Grubbs test for one outlier
## 
## data:  data$Precipitation
## G = 7.14750, U = 0.97199, p-value = 5.607e-10
## alternative hypothesis: highest value 2031585 is an outlier
```

Remove the precipitation outlier

``` r
data <- data %>%
  filter(Precipitation < 1000000)
```

We will also add a higher resolution time variable which is the number
of months from the start of the survey, rather than year

``` r
data$YearMonth <- (((data$Year - 2005) * 12) + data$Month) - 9
# the 9 is because the first surveys were in october
```

There doesn’t appear to be interactions between year and SST or
precipitation, but there is a non-linear effect of Year. It also looks
like there are different intercepts for management or substrate, but
only minor differences in slopes - we will test them in case.

``` r
p1 <- ggplot(data, aes(Year, Total.coral.cover, colour = Substrate)) +
  theme(legend.position = "bottom") +
  labs(x = "Year", y = "Proportion coral cover") +
  geom_point() +
  geom_smooth(method = "loess")

p2 <- ggplot(data, aes(Year, Total.coral.cover, colour = Management)) +
  theme(legend.position = "bottom") +
  labs(x = "Year", y = "Proportion coral cover") +
  geom_point() +
  geom_smooth(method = "loess")

p3 <- ggplot(data, aes(Year, Total.coral.cover, colour = Depth)) +
  theme(legend.position = "bottom") +
  labs(x = "Year", y = "Proportion coral cover") +
  geom_point() +
  geom_smooth(method = "loess")

p4 <- ggplot(data, aes(YearMonth, Total.coral.cover, colour = Exposure)) +
  theme(legend.position = "bottom") +
  labs(x = "Year", y = "Proportion coral cover") +
  geom_point() +
  geom_smooth(method = "loess")
grid.arrange(p1, p2, p3, p4, ncol = 2, nrow = 2)
```

![](Total_coral_cover_files/figure-gfm/unnamed-chunk-9-1.png)<!-- -->

It is unlikely that non-linear terms are required for precipitation or
sea-surface temperature.

``` r
p1 <- ggplot(data, aes(sst, Total.coral.cover, colour = Substrate)) +
  theme(legend.position = "bottom") +
  labs(x = "Monthly sea surface temperature (SST)", y = "Proportion coral cover") +
  geom_point() +
  geom_smooth(method = "loess")

p2 <- ggplot(data, aes(Precipitation, Total.coral.cover, colour = Management)) +
  theme(legend.position = "bottom") +
  labs(x = "Monthly precipitation", y = "Proportion coral cover") +
  geom_point() +
  geom_smooth(method = "loess")
grid.arrange(p1, p2, ncol = 2, nrow = 1)
```

![](Total_coral_cover_files/figure-gfm/unnamed-chunk-10-1.png)<!-- -->

And there are no major correlations between the continuous predictors.

``` r
pairs(~ sst + Precipitation + YearMonth, data = data, panel = panel.smooth)
```

![](Total_coral_cover_files/figure-gfm/unnamed-chunk-11-1.png)<!-- -->

## Model fitting

We investigate the change in proportion coral cover using logistic
generalised additive mixed-effects models. We will fit a random effects
structure of varying intercept of site, but not with varying slopes as
sites are geographically close together in relation to the spatial
structure of the climate variables. We are also interested in the
interactions between Year and Management, and Year and Substrate.

First the the full model, including an interaction smooth term between
Year and Management and Year and Substrate, and site as a random effect.

``` r
mod1  <-  bam(Total.coral.cover ~ Management + Substrate + sst + Precipitation +
                Depth + Exposure +
                  s(YearMonth, by = Management) + s(YearMonth, by = Substrate) +
                  s(Sitenumber, bs = "re"),
               family = "binomial", method = "ML", data = data)
```

    ## Warning in eval(family$initialize): non-integer #successes in a binomial glm!

The residuals look good

``` r
par(mfrow = c(1, 2))
check_resid(mod1, split_pred = "Sitenumber", select = c(1, 2), ask = FALSE)
```

![](Total_coral_cover_files/figure-gfm/unnamed-chunk-13-1.png)<!-- -->

But potentially we may have some autocorrelation structure in the
residuals

``` r
acf_resid(mod1)
```

![](Total_coral_cover_files/figure-gfm/unnamed-chunk-14-1.png)<!-- -->

There doesn’t appear to be any major issues with autocorrelation but we
can fit a model with an AR term for comparison to make sure.

``` r
dataAR <- start_event(data, column = "YearMonth", event = c("Sitenumber"))
mod1AR1 <-  bam(Total.coral.cover ~ Management + Substrate + sst + Precipitation +
                  Depth + Exposure +
                  s(YearMonth, by = Management) + s(YearMonth, by = Substrate) +
                  s(Sitenumber, bs = "re"),
               family = "binomial", method = "ML", data = dataAR,
                AR.start = dataAR$start.event)
```

    ## Warning in eval(family$initialize): non-integer #successes in a binomial glm!

There is no improvement from adding an AR term

``` r
par(mfrow = c(1, 2), mar = c(4, 4, 4, 1))
pacf(resid(mod1)   , ylim = c(-0.03, 0.25), main = "pACF")
pacf(resid(mod1AR1), ylim = c(-0.03, 0.25), main = "pACF - Year")
```

![](Total_coral_cover_files/figure-gfm/unnamed-chunk-16-1.png)<!-- -->

It looks like it is likely we can remove the interaction between year
and substrate

``` r
summary(mod1)
```

    ## 
    ## Family: binomial 
    ## Link function: logit 
    ## 
    ## Formula:
    ## Total.coral.cover ~ Management + Substrate + sst + Precipitation + 
    ##     Depth + Exposure + s(YearMonth, by = Management) + s(YearMonth, 
    ##     by = Substrate) + s(Sitenumber, bs = "re")
    ## 
    ## Parametric coefficients:
    ##                         Estimate Std. Error z value Pr(>|z|)  
    ## (Intercept)           -2.047e+00  1.851e+00  -1.106   0.2686  
    ## ManagementUnprotected -3.997e-01  1.768e-01  -2.261   0.0237 *
    ## SubstrateGranitic      2.467e-01  1.315e-01   1.876   0.0606 .
    ## sst                    2.850e-02  6.136e-02   0.464   0.6423  
    ## Precipitation         -2.833e-06  6.705e-06  -0.423   0.6726  
    ## DepthDeep              2.055e-01  3.698e-01   0.556   0.5783  
    ## DepthShallow           3.109e-01  3.691e-01   0.842   0.3996  
    ## ExposureOut            2.045e-01  1.925e-01   1.063   0.2880  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                      edf Ref.df Chi.sq p-value    
    ## s(YearMonth):ManagementProtected   1.740  2.436 17.418 0.00354 ** 
    ## s(YearMonth):ManagementUnprotected 3.008  3.785 28.490 1.6e-05 ***
    ## s(YearMonth):SubstrateCarbonate    1.000  1.000  0.118 0.73162    
    ## s(YearMonth):SubstrateGranitic     1.000  1.000  0.179 0.67195    
    ## s(Sitenumber)                      1.092 21.000  1.427 0.16622    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Rank: 67/68
    ## R-sq.(adj) =   0.32   Deviance explained = 31.9%
    ## -ML = 1750.9  Scale est. = 1         n = 1791

There is no significant improvement in retaining the interaction.

``` r
mod2  <- update(mod1, .~. -s(YearMonth, by = Substrate))
```

    ## Warning in eval(family$initialize): non-integer #successes in a binomial glm!

``` r
compareML(mod1, mod2, print.output = TRUE, suggest.report = TRUE)
```

    ## mod1: Total.coral.cover ~ Management + Substrate + sst + Precipitation + 
    ##     Depth + Exposure + s(YearMonth, by = Management) + s(YearMonth, 
    ##     by = Substrate) + s(Sitenumber, bs = "re")
    ## 
    ## mod2: Total.coral.cover ~ Management + Substrate + sst + Precipitation + 
    ##     Depth + Exposure + s(YearMonth, by = Management) + s(Sitenumber, 
    ##     bs = "re")

    ## Warning in sprintf(" ", h1): one argument not used by format ' '

    ## 
    ## Report suggestion: The Chi-Square test on the ML scores indicates that model mod1 is [not significantly?] better than model mod2 (X2(4.00)=0.110, p>.1).
    ## -----
    ##   Model    Score Edf Difference    Df p.value Sig.
    ## 1  mod2 1751.036  13                              
    ## 2  mod1 1750.926  17      0.110 4.000   0.994     
    ## 
    ## AIC difference: 2.38, model mod2 has lower AIC.

    ## Warning in compareML(mod1, mod2, print.output = TRUE, suggest.report = TRUE): Only small difference in ML...

We an see strong effects of the interaction between Year and Management
now, but less support for depth, Exposure, sst or precipitation.

``` r
summary(mod2)
```

    ## 
    ## Family: binomial 
    ## Link function: logit 
    ## 
    ## Formula:
    ## Total.coral.cover ~ Management + Substrate + sst + Precipitation + 
    ##     Depth + Exposure + s(YearMonth, by = Management) + s(Sitenumber, 
    ##     bs = "re")
    ## 
    ## Parametric coefficients:
    ##                         Estimate Std. Error z value Pr(>|z|)  
    ## (Intercept)           -2.020e+00  1.851e+00  -1.092   0.2749  
    ## ManagementUnprotected -3.994e-01  1.765e-01  -2.263   0.0236 *
    ## SubstrateGranitic      2.453e-01  1.312e-01   1.870   0.0615 .
    ## sst                    2.777e-02  6.138e-02   0.453   0.6509  
    ## Precipitation         -2.874e-06  6.702e-06  -0.429   0.6680  
    ## DepthDeep              2.033e-01  3.695e-01   0.550   0.5821  
    ## DepthShallow           3.087e-01  3.688e-01   0.837   0.4025  
    ## ExposureOut            2.018e-01  1.920e-01   1.051   0.2934  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                      edf Ref.df Chi.sq  p-value    
    ## s(YearMonth):ManagementProtected   2.744  3.441 15.826  0.00254 ** 
    ## s(YearMonth):ManagementUnprotected 3.007  3.784 27.849 1.96e-05 ***
    ## s(Sitenumber)                      1.035 21.000  1.345  0.17076    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =   0.32   Deviance explained = 31.8%
    ## -ML =   1751  Scale est. = 1         n = 1791

We can try removing each of them in turn. It looks like there is strong
support for removing Depth.

``` r
mod3a  <- update(mod2, .~. -Exposure)
mod3b  <- update(mod2, .~. -Depth)
mod3c  <- update(mod2, .~. -Precipitation)
mod3d  <- update(mod2, .~. -sst)

### look at the comparisons against the previous model
data.frame(model = c("mod2", "mod3a", "mod3b", "mod3c", "mod3d"),
           AIC = c(AIC(mod2), AIC(mod3a), AIC(mod3b), AIC(mod3c), AIC(mod3d)),
           Score = c(compareML(mod2, mod3a, print.output = FALSE)$m1$Score,
                     compareML(mod2, mod3a, print.output = FALSE)$m2$Score,
                     compareML(mod2, mod3b, print.output = FALSE)$m2$Score,
                     compareML(mod2, mod3c, print.output = FALSE)$m2$Score,
                     compareML(mod2, mod3d, print.output = FALSE)$m2$Score),
           p.val = c(NA,
                     compareML(mod2, mod3a, print.output = FALSE)$table[2, "p.value"],
                     compareML(mod2, mod3b, print.output = FALSE)$table[2, "p.value"],
                     compareML(mod2, mod3c, print.output = FALSE)$table[2, "p.value"],
                     compareML(mod2, mod3d, print.output = FALSE)$table[2, "p.value"]))
```

    ##   model      AIC    Score p.val
    ## 1  mod2 1457.219 1751.036  <NA>
    ## 2 mod3a 1455.307 1751.631 0.275
    ## 3 mod3b 1454.235 1751.841 0.447
    ## 4 mod3c 1455.546 1751.075 0.781
    ## 5 mod3d 1455.983 1751.124 0.675

And continue examining removing the other predictors

``` r
summary(mod3b)
```

    ## 
    ## Family: binomial 
    ## Link function: logit 
    ## 
    ## Formula:
    ## Total.coral.cover ~ Management + Substrate + sst + Precipitation + 
    ##     Exposure + s(YearMonth, by = Management) + s(Sitenumber, 
    ##     bs = "re")
    ## 
    ## Parametric coefficients:
    ##                         Estimate Std. Error z value Pr(>|z|)  
    ## (Intercept)           -1.667e+00  1.791e+00  -0.931   0.3521  
    ## ManagementUnprotected -4.000e-01  1.766e-01  -2.264   0.0235 *
    ## SubstrateGranitic      2.450e-01  1.314e-01   1.865   0.0622 .
    ## sst                    2.358e-02  6.126e-02   0.385   0.7003  
    ## Precipitation         -2.429e-06  6.672e-06  -0.364   0.7158  
    ## ExposureOut            2.006e-01  1.923e-01   1.043   0.2970  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                      edf Ref.df Chi.sq p-value    
    ## s(YearMonth):ManagementProtected   2.849  3.574 19.264 0.00067 ***
    ## s(YearMonth):ManagementUnprotected 3.243  4.051 40.176 < 2e-16 ***
    ## s(Sitenumber)                      1.091 21.000  1.422 0.16768    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =  0.318   Deviance explained = 31.5%
    ## -ML = 1751.8  Scale est. = 1         n = 1791

And now remove Thermal regime

``` r
mod4a  <- update(mod3b, .~. -Exposure)
mod4b  <- update(mod3b, .~. -Precipitation)
mod4c  <- update(mod3b, .~. -sst)

### look at the comparisons against the previous model
data.frame(model = c("mod3b", "mod4a", "mod4b", "mod4c"),
           AIC = c(AIC(mod3b), AIC(mod4a), AIC(mod4b), AIC(mod4c)),
           Score = c(compareML(mod3b, mod4a, print.output = FALSE)$m1$Score,
                     compareML(mod3b, mod4a, print.output = FALSE)$m2$Score,
                     compareML(mod3b, mod4b, print.output = FALSE)$m2$Score,
                     compareML(mod3b, mod4c, print.output = FALSE)$m2$Score),
           p.val = c(NA,
                     compareML(mod3b, mod4a, print.output = FALSE)$table[2, "p.value"],
                     compareML(mod3b, mod4b, print.output = FALSE)$table[2, "p.value"],
                     compareML(mod3b, mod4c, print.output = FALSE)$table[2, "p.value"]))
```

    ##   model      AIC    Score p.val
    ## 1 mod3b 1454.235 1751.841  <NA>
    ## 2 mod4a 1452.338 1752.400 0.290
    ## 3 mod4b 1452.618 1751.835  <NA>
    ## 4 mod4c 1452.971 1751.881 0.778

Precipitation and SST still need investigating

``` r
summary(mod4a)
```

    ## 
    ## Family: binomial 
    ## Link function: logit 
    ## 
    ## Formula:
    ## Total.coral.cover ~ Management + Substrate + sst + Precipitation + 
    ##     s(YearMonth, by = Management) + s(Sitenumber, bs = "re")
    ## 
    ## Parametric coefficients:
    ##                         Estimate Std. Error z value Pr(>|z|)   
    ## (Intercept)           -1.657e+00  1.792e+00  -0.925  0.35510   
    ## ManagementUnprotected -2.754e-01  1.308e-01  -2.105  0.03526 * 
    ## SubstrateGranitic      3.127e-01  1.157e-01   2.703  0.00687 **
    ## sst                    2.357e-02  6.128e-02   0.385  0.70046   
    ## Precipitation         -2.157e-06  6.676e-06  -0.323  0.74668   
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                      edf Ref.df Chi.sq  p-value    
    ## s(YearMonth):ManagementProtected   2.846   3.57 19.140 0.000707 ***
    ## s(YearMonth):ManagementUnprotected 3.242   4.05 40.284  < 2e-16 ***
    ## s(Sitenumber)                      1.400  22.00  1.754 0.198190    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =  0.319   Deviance explained = 31.3%
    ## -ML = 1752.4  Scale est. = 1         n = 1791

Lets remove precipitation

``` r
mod5a  <- update(mod4a, .~. -Precipitation)
mod5b  <- update(mod4a, .~. -sst)

### look at the comparisons against the previous model
data.frame(model = c("mod4a", "mod5a", "mod5b"),
           AIC = c(AIC(mod4a), AIC(mod5a), AIC(mod5b)),
           Score = c(compareML(mod4a, mod5a, print.output = FALSE)$m1$Score,
                     compareML(mod4a, mod5a, print.output = FALSE)$m2$Score,
                     compareML(mod4a, mod5b, print.output = FALSE)$m2$Score),
           p.val = c(NA,
                     compareML(mod4a, mod5a, print.output = FALSE)$table[2, "p.value"],
                     compareML(mod4a, mod5b, print.output = FALSE)$table[2, "p.value"]))
```

    ##   model      AIC    Score p.val
    ## 1 mod4a 1452.338 1752.400  <NA>
    ## 2 mod5a 1450.731 1752.387  <NA>
    ## 3 mod5b 1451.112 1752.436 0.790

And finally examine removing SST

``` r
summary(mod5a)
```

    ## 
    ## Family: binomial 
    ## Link function: logit 
    ## 
    ## Formula:
    ## Total.coral.cover ~ Management + Substrate + sst + s(YearMonth, 
    ##     by = Management) + s(Sitenumber, bs = "re")
    ## 
    ## Parametric coefficients:
    ##                       Estimate Std. Error z value Pr(>|z|)   
    ## (Intercept)           -1.58663    1.78442  -0.889  0.37392   
    ## ManagementUnprotected -0.27233    0.13137  -2.073  0.03816 * 
    ## SubstrateGranitic      0.31176    0.11638   2.679  0.00739 **
    ## sst                    0.02003    0.06055   0.331  0.74078   
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                      edf Ref.df Chi.sq  p-value    
    ## s(YearMonth):ManagementProtected   2.865  3.593 19.912 0.000495 ***
    ## s(YearMonth):ManagementUnprotected 3.301  4.118 45.551  < 2e-16 ***
    ## s(Sitenumber)                      1.636 22.000  2.067 0.190722    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =  0.321   Deviance explained = 31.5%
    ## -ML = 1752.4  Scale est. = 1         n = 1791

And little support for SST either

``` r
mod6  <- update(mod5a, .~. -sst)
compareML(mod5a, mod6, print.output = TRUE, suggest.report = TRUE)
```

    ## mod5a: Total.coral.cover ~ Management + Substrate + sst + s(YearMonth, 
    ##     by = Management) + s(Sitenumber, bs = "re")
    ## 
    ## mod6: Total.coral.cover ~ Management + Substrate + s(YearMonth, by = Management) + 
    ##     s(Sitenumber, bs = "re")
    ## 
    ## Report suggestion: The Chi-Square test on the ML scores indicates that model mod5a is [not significantly?] better than model mod6 (X2(1.00)=0.043, p>.1).
    ## -----
    ##   Model    Score Edf Difference    Df p.value Sig.
    ## 1  mod6 1752.430   8                              
    ## 2 mod5a 1752.387   9      0.043 1.000   0.769     
    ## 
    ## AIC difference: 1.36, model mod6 has lower AIC.

All remaining terms are significant. The summary of final model

``` r
summary(mod6)
```

    ## 
    ## Family: binomial 
    ## Link function: logit 
    ## 
    ## Formula:
    ## Total.coral.cover ~ Management + Substrate + s(YearMonth, by = Management) + 
    ##     s(Sitenumber, bs = "re")
    ## 
    ## Parametric coefficients:
    ##                       Estimate Std. Error z value Pr(>|z|)    
    ## (Intercept)            -0.9979     0.1189  -8.395  < 2e-16 ***
    ## ManagementUnprotected  -0.2761     0.1314  -2.101  0.03565 *  
    ## SubstrateGranitic       0.3130     0.1168   2.679  0.00737 ** 
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                      edf Ref.df Chi.sq  p-value    
    ## s(YearMonth):ManagementProtected   2.879  3.607 19.881 0.000508 ***
    ## s(YearMonth):ManagementUnprotected 3.324  4.138 45.539  < 2e-16 ***
    ## s(Sitenumber)                      1.783 22.000  2.269 0.184170    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =  0.322   Deviance explained = 31.6%
    ## -ML = 1752.4  Scale est. = 1         n = 1791

A final check of the residuals suggests no major issues

``` r
par(mfrow = c(2, 2))
diagnostics(mod6, ask = FALSE, print.summary = FALSE, plot = c(1, 3, 4))
pacf(resid(mod6), main = "pACF")
```

![](Total_coral_cover_files/figure-gfm/unnamed-chunk-28-1.png)<!-- -->

And a look at the partial effects of all remaining model terms

``` r
plot(mod6, pages = 1, all.terms = TRUE, shade = TRUE)
```

![](Total_coral_cover_files/figure-gfm/unnamed-chunk-29-1.png)<!-- -->

### Check results with subsampled data

Finally, rebuild the model using only the subsampled data.

``` r
dataSubset$YearMonth <- (((dataSubset$Year - 2005) * 12) + dataSubset$Month) - 9
# the 9 is because the first surveys were in october

mod6sub <- bam(Total.coral.cover ~ Management + Substrate +
                 s(YearMonth, by = Management) + s(Sitenumber, bs = "re"),
               data = dataSubset)
summary(mod6sub)
```

    ## 
    ## Family: gaussian 
    ## Link function: identity 
    ## 
    ## Formula:
    ## Total.coral.cover ~ Management + Substrate + s(YearMonth, by = Management) + 
    ##     s(Sitenumber, bs = "re")
    ## 
    ## Parametric coefficients:
    ##                       Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)            0.24669    0.02465  10.006  < 2e-16 ***
    ## ManagementUnprotected -0.07284    0.03049  -2.389 0.017165 *  
    ## SubstrateGranitic      0.11037    0.03053   3.615 0.000321 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                      edf Ref.df      F p-value    
    ## s(YearMonth):ManagementProtected   7.914  8.686 28.996  <2e-16 ***
    ## s(YearMonth):ManagementUnprotected 6.420  7.552 16.888  <2e-16 ***
    ## s(Sitenumber)                      6.133  7.000  8.377  <2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =  0.449   Deviance explained = 46.6%
    ## fREML = -409.51  Scale est. = 0.017013  n = 737

The results of the model are very similar to that using the full data
set suggesting the full model is robust to it’s unbalanced design.

## Plot the response curves

These are the summed effects (excluding the random efects) and compare
to the raw means.

``` r
dd <- expand.grid(YearMonth = seq(1, max(data$YearMonth), 1),
                  Substrate = c("Carbonate", "Granitic"),
                  Management = c("Protected", "Unprotected"),
                  Sitenumber = 21)
pred <- predict(mod6, newdata = dd, se = TRUE, terms = NULL, type = "response",
                exclude = "s(Sitenumber)")
dd$pred <- pred$fit
dd$ll   <- pred$fit - pred$se.fit
dd$ul   <- pred$fit + pred$se.fit

### raw means
means <- data %>%
  group_by(Management, Substrate, Year) %>%
  summarise(meanCo = mean(Total.coral.cover),
            seCo = sd(Total.coral.cover) / length(Total.coral.cover))
```

    ## `summarise()` has grouped output by 'Management', 'Substrate'. You can override using the `.groups` argument.

``` r
means$YearMonth <- ((means$Year - 2004) * 11) - 6

### plot
p <- ggplot() +
  theme(panel.grid = element_blank(),
        panel.background = element_rect(fill = NA, colour = "black"),
        legend.position = "bottom") +
  facet_wrap(~Management) +
  labs(x = "Year", y = "Total coral cover") +
  scale_x_continuous(breaks = seq(9, 163, 12), labels = 2006:2018) +
  geom_ribbon(data = dd,
              aes(YearMonth, pred, ymin = ll, ymax = ul,
                  group = Substrate, colour = Substrate),
              alpha = 0.25, colour = NA) +
  geom_line(data = dd,
            aes(YearMonth, pred, group = Substrate, colour = Substrate),
            lwd = 2)

p + geom_point(data = means,
               aes(x = YearMonth, y = meanCo, group = Substrate, colour = Substrate)) +
  geom_errorbar(data = means,
                aes(x = YearMonth, y = meanCo, ymin = meanCo - seCo, ymax = meanCo + seCo,
                    group = Substrate, colour = Substrate), width = 0.3) +
  geom_line(data = means,
            aes(x = YearMonth, y = meanCo, group = Substrate, colour = Substrate))
```

![](Total_coral_cover_files/figure-gfm/unnamed-chunk-31-1.png)<!-- -->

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
