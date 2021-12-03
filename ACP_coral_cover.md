
# **Supplementary material - Analysis for proportion acropora coral cover**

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
acropora coral cover will be modelled using generalised additive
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
              select = c("Total.ACP", "Sitenumber", "Year", "Month", "Substrate",
                         "Management", "Thermal_regime", "Depth", "sst", "rain",
                         "long", "lat"),
              colClasses = list("factor" = c("Sitenumber", "Substrate", "Management",
                                             "Thermal_regime", "Depth"),
                                "numeric" = c("Total.ACP", "Year", "Month", "sst",
                                              "rain", "long", "lat")))
data <- dplyr::rename(data, Exposure = Thermal_regime, Precipitation = rain)
str(data)
```

    ## Classes 'data.table' and 'data.frame':   1826 obs. of  12 variables:
    ##  $ Total.ACP    : num  0.01 0.01 0.02 0.01 0.01 0 0 0.32 0.24 0.37 ...
    ##  $ Sitenumber   : Factor w/ 24 levels "1","10","11",..: 23 23 23 23 23 24 24 23 23 23 ...
    ##  $ Year         : num  2008 2008 2008 2008 2008 ...
    ##  $ Month        : num  5 5 5 5 5 5 5 5 5 5 ...
    ##  $ Substrate    : Factor w/ 2 levels "Carbonate","Granitic": 2 2 2 2 2 1 1 2 2 2 ...
    ##  $ Management   : Factor w/ 2 levels "Protected","Unprotected": 2 2 2 2 2 2 2 2 2 2 ...
    ##  $ Exposure     : Factor w/ 2 levels "Bay","Out": 2 2 2 2 2 1 1 2 2 2 ...
    ##  $ Depth        : Factor w/ 3 levels "","Deep","Shallow": 2 3 2 2 3 2 3 2 2 2 ...
    ##  $ sst          : num  28.5 28.5 28.5 28.5 28.5 ...
    ##  $ Precipitation: num  14767 14767 14767 14767 14767 ...
    ##  $ long         : num  55.4 55.4 55.4 55.4 55.4 ...
    ##  $ lat          : num  -4.62 -4.62 -4.62 -4.62 -4.62 ...
    ##  - attr(*, ".internal.selfref")=<externalptr>

We have:

-   Total.ACP = proportion of ACP coral cover;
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

![](ACP_coral_cover_files/figure-gfm/unnamed-chunk-3-1.png)<!-- -->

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

![](ACP_coral_cover_files/figure-gfm/unnamed-chunk-4-1.png)<!-- -->

### Examination of variables

There is one extreme outlier value in precipitation that needs to be
removed

``` r
par(mfrow = c(3, 1), mar = c(4, 4, 1, 1))
hist(data$Total.ACP, main = NULL, xlab = "Total ACP")
hist(data$sst, main = NULL, xlab = "Monthly sea surface temperature (SST)")
hist(data$Precipitation, main = NULL, xlab = "Monthly precipitation")
```

![](ACP_coral_cover_files/figure-gfm/unnamed-chunk-5-1.png)<!-- -->

This is confirmed by the grubb’s outlier test and the value must be
removed to enable model fitting, where as there are no major issues with
the monthly sea surface temperature (SST) or total coral cover data

``` r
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
p1 <- ggplot(data, aes(Year, Total.ACP, colour = Substrate)) +
  theme(legend.position = "bottom") +
  labs(x = "Year", y = "Proportion coral cover") +
  geom_point() +
  geom_smooth(method = "loess")

p2 <- ggplot(data, aes(Year, Total.ACP, colour = Management)) +
  theme(legend.position = "bottom") +
  labs(x = "Year", y = "Proportion coral cover") +
  geom_point() +
  geom_smooth(method = "loess")

p3 <- ggplot(data, aes(Year, Total.ACP, colour = Depth)) +
  theme(legend.position = "bottom") +
  labs(x = "Year", y = "Proportion coral cover") +
  geom_point() +
  geom_smooth(method = "loess")

p4 <- ggplot(data, aes(Year, Total.ACP, colour = Exposure)) +
  theme(legend.position = "bottom") +
  labs(x = "Year", y = "Proportion coral cover") +
  geom_point() +
  geom_smooth(method = "loess")
grid.arrange(p1, p2, p3, p4, ncol = 2, nrow = 2)
```

![](ACP_coral_cover_files/figure-gfm/unnamed-chunk-9-1.png)<!-- -->

It is unlikely that non-linear terms are required for precipitation or
sea-surface temperature.

``` r
p1 <- ggplot(data, aes(sst, Total.ACP, colour = Substrate)) +
  theme(legend.position = "bottom") +
  labs(x = "Monthly sea surface temperature (SST)", y = "Proportion ACP") +
  geom_point() +
  geom_smooth(method = "loess")

p2 <- ggplot(data, aes(Precipitation, Total.ACP, colour = Management)) +
  theme(legend.position = "bottom") +
  labs(x = "Monthly precipitation", y = "Proportion ACP") +
  geom_point() +
  geom_smooth(method = "loess")
grid.arrange(p1, p2, ncol = 2, nrow = 1)
```

![](ACP_coral_cover_files/figure-gfm/unnamed-chunk-10-1.png)<!-- -->

And there are no major correlations between the continuous predictors.

``` r
pairs(~ sst + Precipitation + YearMonth, data = data, panel = panel.smooth)
```

![](ACP_coral_cover_files/figure-gfm/unnamed-chunk-11-1.png)<!-- -->

## Model fitting

We investigated the change in proportion coral cover using logistic
generalised additive mixed-effects models. We will fit a random effects
structure of varying intercept of site, but not with varying slopes as
sites are geographically close together in relation to the spatial
stucture of the climate variables. We are also interested in the
interactions between Year and Management, and Year and Substrate.

First the the full model, including an interaction smooth term between
Year and Management and Year and Substrate, and site as a random effect.

``` r
mod1 <- bam(Total.ACP ~ Management + Substrate + sst + Precipitation + Depth + Exposure +
                  s(YearMonth, by = Management) + s(YearMonth, by = Substrate) + 
                  s(Sitenumber, bs = "re"), 
               family = "binomial", method = "ML", data = data)
```

    ## Warning in eval(family$initialize): non-integer #successes in a binomial glm!

The residuals are a little skewed and we will have to bear that in mind
when interpreting results.

``` r
par(mfrow = c(1, 2))
check_resid(mod1, split_pred = "Sitenumber", select = c(1, 2), ask = FALSE)
```

![](ACP_coral_cover_files/figure-gfm/unnamed-chunk-13-1.png)<!-- -->

But potentially we may have some autocorrelation structure in the
residuals

``` r
acf_resid(mod1)
```

![](ACP_coral_cover_files/figure-gfm/unnamed-chunk-14-1.png)<!-- -->

There is a small issue with autocorrelation. We can fit a model with an
AR term for comparison to make sure.

``` r
dataAR <- start_event(data, column = "YearMonth", event = c("Sitenumber"))
mod1AR1 <- bam(Total.ACP ~ Management + Substrate + sst + Precipitation + Depth +Exposure+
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

![](ACP_coral_cover_files/figure-gfm/unnamed-chunk-16-1.png)<!-- -->

First ets examine the interaction between year and management

``` r
summary(mod1)
```

    ## 
    ## Family: binomial 
    ## Link function: logit 
    ## 
    ## Formula:
    ## Total.ACP ~ Management + Substrate + sst + Precipitation + Depth + 
    ##     Exposure + s(YearMonth, by = Management) + s(YearMonth, by = Substrate) + 
    ##     s(Sitenumber, bs = "re")
    ## 
    ## Parametric coefficients:
    ##                         Estimate Std. Error z value Pr(>|z|)  
    ## (Intercept)           -7.522e+00  3.148e+00  -2.390   0.0169 *
    ## ManagementUnprotected -3.912e-01  2.897e-01  -1.350   0.1769  
    ## SubstrateGranitic      4.720e-01  2.747e-01   1.718   0.0857 .
    ## sst                    1.607e-01  1.025e-01   1.569   0.1168  
    ## Precipitation         -3.263e-06  1.139e-05  -0.287   0.7745  
    ## DepthDeep              3.246e-01  8.489e-01   0.382   0.7022  
    ## DepthShallow           3.454e-01  8.487e-01   0.407   0.6840  
    ## ExposureOut           -1.297e-01  3.192e-01  -0.406   0.6844  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                      edf Ref.df Chi.sq  p-value    
    ## s(YearMonth):ManagementProtected   1.000  1.000  0.676   0.4112    
    ## s(YearMonth):ManagementUnprotected 1.000  1.000  0.852   0.3561    
    ## s(YearMonth):SubstrateCarbonate    3.690  4.626 35.524 1.31e-06 ***
    ## s(YearMonth):SubstrateGranitic     2.384  3.265 24.122 3.20e-05 ***
    ## s(Sitenumber)                      3.079 21.000  4.488   0.0894 .  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Rank: 67/68
    ## R-sq.(adj) =  0.398   Deviance explained = 45.8%
    ## -ML = 1747.9  Scale est. = 1         n = 1791

Yes, the interaction should be removed

``` r
mod2  <- update(mod1, .~. -s(YearMonth, by = Management))
```

    ## Warning in eval(family$initialize): non-integer #successes in a binomial glm!

``` r
compareML(mod1, mod2, print.output = TRUE, suggest.report = TRUE)
```

    ## mod1: Total.ACP ~ Management + Substrate + sst + Precipitation + Depth + 
    ##     Exposure + s(YearMonth, by = Management) + s(YearMonth, by = Substrate) + 
    ##     s(Sitenumber, bs = "re")
    ## 
    ## mod2: Total.ACP ~ Management + Substrate + sst + Precipitation + Depth + 
    ##     Exposure + s(YearMonth, by = Substrate) + s(Sitenumber, bs = "re")
    ## 
    ## Model mod2 preferred: lower ML score (0.016), and lower df (4.000).
    ## -----
    ##   Model    Score Edf Difference    Df
    ## 1  mod1 1747.937  17                 
    ## 2  mod2 1747.921  13     -0.016 4.000
    ## 
    ## AIC difference: -1.35, model mod1 has lower AIC.

    ## Warning in compareML(mod1, mod2, print.output = TRUE, suggest.report = TRUE): Only small difference in ML...

We can see strong effects of the interaction between Year and Substrate
now, but less support for depth, Exposure, precipitation. sst and
Management.

``` r
summary(mod2)
```

    ## 
    ## Family: binomial 
    ## Link function: logit 
    ## 
    ## Formula:
    ## Total.ACP ~ Management + Substrate + sst + Precipitation + Depth + 
    ##     Exposure + s(YearMonth, by = Substrate) + s(Sitenumber, bs = "re")
    ## 
    ## Parametric coefficients:
    ##                         Estimate Std. Error z value Pr(>|z|)  
    ## (Intercept)           -7.628e+00  3.135e+00  -2.433   0.0150 *
    ## ManagementUnprotected -4.067e-01  2.876e-01  -1.414   0.1574  
    ## SubstrateGranitic      4.682e-01  2.749e-01   1.703   0.0885 .
    ## sst                    1.647e-01  1.020e-01   1.615   0.1063  
    ## Precipitation         -2.948e-06  1.136e-05  -0.259   0.7953  
    ## DepthDeep              3.212e-01  8.467e-01   0.379   0.7044  
    ## DepthShallow           3.423e-01  8.465e-01   0.404   0.6859  
    ## ExposureOut           -1.252e-01  3.198e-01  -0.392   0.6954  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                   edf Ref.df Chi.sq  p-value    
    ## s(YearMonth):SubstrateCarbonate 3.681  4.615 37.630 1.31e-06 ***
    ## s(YearMonth):SubstrateGranitic  3.373  4.250 26.886 3.07e-05 ***
    ## s(Sitenumber)                   3.169 21.000  4.642   0.0868 .  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =  0.397   Deviance explained = 45.8%
    ## -ML = 1747.9  Scale est. = 1         n = 1791

We can try removing them in turn. It looks like there is strong support
for removing Depth.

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
    ## 1  mod2 459.8684 1747.921  <NA>
    ## 2 mod3a 458.2615 1747.752  <NA>
    ## 3 mod3b 456.5526 1748.469 0.578
    ## 4 mod3c 458.1880 1747.808  <NA>
    ## 5 mod3d 460.1321 1748.618 0.238

And continue examining removing the other predictors

``` r
summary(mod3b)
```

    ## 
    ## Family: binomial 
    ## Link function: logit 
    ## 
    ## Formula:
    ## Total.ACP ~ Management + Substrate + sst + Precipitation + Exposure + 
    ##     s(YearMonth, by = Substrate) + s(Sitenumber, bs = "re")
    ## 
    ## Parametric coefficients:
    ##                         Estimate Std. Error z value Pr(>|z|)  
    ## (Intercept)           -7.269e+00  3.009e+00  -2.416   0.0157 *
    ## ManagementUnprotected -4.065e-01  2.879e-01  -1.412   0.1579  
    ## SubstrateGranitic      4.645e-01  2.738e-01   1.696   0.0898 .
    ## sst                    1.628e-01  1.020e-01   1.597   0.1103  
    ## Precipitation         -2.650e-06  1.132e-05  -0.234   0.8149  
    ## ExposureOut           -1.254e-01  3.200e-01  -0.392   0.6952  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                   edf Ref.df Chi.sq  p-value    
    ## s(YearMonth):SubstrateCarbonate 3.767  4.721 41.205  < 2e-16 ***
    ## s(YearMonth):SubstrateGranitic  3.560  4.458 32.594 4.16e-06 ***
    ## s(Sitenumber)                   3.188 21.000  4.677   0.0859 .  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =  0.398   Deviance explained = 45.8%
    ## -ML = 1748.5  Scale est. = 1         n = 1791

Next we remove thermal regime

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
    ## 1 mod3b 456.5526 1748.469  <NA>
    ## 2 mod4a 454.9467 1748.298  <NA>
    ## 3 mod4b 454.8469 1748.343  <NA>
    ## 4 mod4c 456.7584 1749.049 0.281

Precipitation and SST still need investigating

``` r
summary(mod4a)
```

    ## 
    ## Family: binomial 
    ## Link function: logit 
    ## 
    ## Formula:
    ## Total.ACP ~ Management + Substrate + sst + Precipitation + s(YearMonth, 
    ##     by = Substrate) + s(Sitenumber, bs = "re")
    ## 
    ## Parametric coefficients:
    ##                         Estimate Std. Error z value Pr(>|z|)  
    ## (Intercept)           -7.222e+00  3.008e+00  -2.401   0.0164 *
    ## ManagementUnprotected -4.856e-01  2.075e-01  -2.340   0.0193 *
    ## SubstrateGranitic      4.214e-01  2.507e-01   1.681   0.0928 .
    ## sst                    1.610e-01  1.019e-01   1.579   0.1143  
    ## Precipitation         -2.650e-06  1.131e-05  -0.234   0.8147  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                   edf Ref.df Chi.sq  p-value    
    ## s(YearMonth):SubstrateCarbonate 3.772  4.727 41.264  < 2e-16 ***
    ## s(YearMonth):SubstrateGranitic  3.560  4.459 32.645 4.09e-06 ***
    ## s(Sitenumber)                   3.622 22.000  5.165   0.0981 .  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =    0.4   Deviance explained =   46%
    ## -ML = 1748.3  Scale est. = 1         n = 1791

We can remove precipitation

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
    ## 1 mod4a 454.9467 1748.298  <NA>
    ## 2 mod5a 453.2458 1748.169  <NA>
    ## 3 mod5b 455.2226 1748.936 0.258

And SST?

``` r
summary(mod5a)
```

    ## 
    ## Family: binomial 
    ## Link function: logit 
    ## 
    ## Formula:
    ## Total.ACP ~ Management + Substrate + sst + s(YearMonth, by = Substrate) + 
    ##     s(Sitenumber, bs = "re")
    ## 
    ## Parametric coefficients:
    ##                       Estimate Std. Error z value Pr(>|z|)  
    ## (Intercept)            -7.2265     3.0143  -2.397   0.0165 *
    ## ManagementUnprotected  -0.4803     0.2069  -2.321   0.0203 *
    ## SubstrateGranitic       0.4197     0.2510   1.672   0.0945 .
    ## sst                     0.1597     0.1020   1.565   0.1175  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                   edf Ref.df Chi.sq  p-value    
    ## s(YearMonth):SubstrateCarbonate 3.790  4.743 42.665  < 2e-16 ***
    ## s(YearMonth):SubstrateGranitic  3.590  4.486 35.075 1.37e-06 ***
    ## s(Sitenumber)                   3.722 22.000  5.328   0.0957 .  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =    0.4   Deviance explained =   46%
    ## -ML = 1748.2  Scale est. = 1         n = 1791

Yes, SST should also be removed

``` r
mod6  <- update(mod5a, .~. -sst)
compareML(mod5b, mod6, print.output = TRUE, suggest.report = TRUE)
```

    ## mod5b: Total.ACP ~ Management + Substrate + Precipitation + s(YearMonth, 
    ##     by = Substrate) + s(Sitenumber, bs = "re")
    ## 
    ## mod6: Total.ACP ~ Management + Substrate + s(YearMonth, by = Substrate) + 
    ##     s(Sitenumber, bs = "re")
    ## 
    ## Model mod6 preferred: lower ML score (0.056), and lower df (1.000).
    ## -----
    ##   Model    Score Edf Difference    Df
    ## 1 mod5b 1748.936   9                 
    ## 2  mod6 1748.880   8     -0.056 1.000
    ## 
    ## AIC difference: 1.76, model mod6 has lower AIC.

All remaining terms are significant. The summary of final model

``` r
summary(mod6)
```

    ## 
    ## Family: binomial 
    ## Link function: logit 
    ## 
    ## Formula:
    ## Total.ACP ~ Management + Substrate + s(YearMonth, by = Substrate) + 
    ##     s(Sitenumber, bs = "re")
    ## 
    ## Parametric coefficients:
    ##                       Estimate Std. Error z value Pr(>|z|)    
    ## (Intercept)            -2.5370     0.2340 -10.840   <2e-16 ***
    ## ManagementUnprotected  -0.5011     0.2128  -2.355   0.0185 *  
    ## SubstrateGranitic       0.4338     0.2564   1.692   0.0906 .  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                   edf Ref.df Chi.sq  p-value    
    ## s(YearMonth):SubstrateCarbonate 3.871  4.836 45.118  < 2e-16 ***
    ## s(YearMonth):SubstrateGranitic  3.645  4.547 35.560 1.14e-06 ***
    ## s(Sitenumber)                   4.559 22.000  6.902   0.0657 .  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =  0.401   Deviance explained = 46.1%
    ## -ML = 1748.9  Scale est. = 1         n = 1791

A final check of the residuals suggests no major issues

``` r
par(mfrow = c(2, 2))
diagnostics(mod6, ask = FALSE, print.summary = FALSE, plot = c(1, 3, 4))
pacf(resid(mod6), main = "pACF")
```

![](ACP_coral_cover_files/figure-gfm/unnamed-chunk-28-1.png)<!-- -->

And a look at the partial effects of all remaining model terms

``` r
plot(mod6, pages = 1, all.terms = TRUE, shade = TRUE)
```

![](ACP_coral_cover_files/figure-gfm/unnamed-chunk-29-1.png)<!-- -->

### Check results with subsampled data

Finally, rebuild the model using only the subsampled data.

``` r
dataSubset$YearMonth <- (((dataSubset$Year - 2005) * 12) + dataSubset$Month) - 9
# the 9 is because the first surveys were in october

mod6sub <- bam(Total.ACP ~ Substrate + Management + s(YearMonth, by = Substrate) + 
                 s(Sitenumber, bs = "re"), data = dataSubset)
summary(mod6sub)
```

    ## 
    ## Family: gaussian 
    ## Link function: identity 
    ## 
    ## Formula:
    ## Total.ACP ~ Substrate + Management + s(YearMonth, by = Substrate) + 
    ##     s(Sitenumber, bs = "re")
    ## 
    ## Parametric coefficients:
    ##                       Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)            0.10728    0.01462   7.338 5.88e-13 ***
    ## SubstrateGranitic      0.01859    0.01801   1.032   0.3024    
    ## ManagementUnprotected -0.04547    0.01803  -2.521   0.0119 *  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                                   edf Ref.df      F p-value    
    ## s(YearMonth):SubstrateCarbonate 8.007  8.735 28.078  <2e-16 ***
    ## s(YearMonth):SubstrateGranitic  5.430  6.551 28.481  <2e-16 ***
    ## s(Sitenumber)                   5.707  7.000  5.754  <2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =   0.42   Deviance explained = 43.7%
    ## fREML = -644.2  Scale est. = 0.0090382  n = 737

The results of the model are very similar to that using the full data
set suggesting the full model is robust to it’s unbalanced design.

## Plot the response curves

These are the summed effects (excluding the random efects).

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
  summarise(meanACP = mean(Total.ACP), seACP = sd(Total.ACP) / length(Total.ACP))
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
  labs(x = "Year", y = "Acropora cover") +
  scale_x_continuous(breaks = seq(9, 163, 12), labels = 2006:2018) +
  geom_ribbon(data = dd,
              aes(YearMonth, pred, ymin = ll, ymax = ul,
                  group = Substrate, colour = Substrate),
              alpha = 0.25, colour = NA) +
  geom_line(data = dd,
            aes(YearMonth, pred, group = Substrate, colour = Substrate),
            lwd = 2)

p + geom_point(data = means,
               aes(x = YearMonth, y = meanACP, group = Substrate, colour = Substrate)) +
  geom_errorbar(data = means,
                aes(x = YearMonth, y = meanACP,
                    ymin = meanACP - seACP, ymax = meanACP + seACP,
                    group = Substrate, colour = Substrate),
                width = 0.3) +
  geom_line(data = means,
            aes(x = YearMonth, y = meanACP, group = Substrate, colour = Substrate))
```

![](ACP_coral_cover_files/figure-gfm/unnamed-chunk-31-1.png)<!-- -->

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
