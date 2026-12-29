# tssynth -- Two-Step Synthetic Control for Stata

This Stata command implements the two-step synthetic control method of Li and Shankar (2024). It also offers a suite of inference and robustness tests and graphical outputs of the results.

To install tssynth in Stata, use the `net install` command:

``` s
net install tssynth, from("https://raw.githubusercontent.com/firouzima/tssynth/master") replace
```

## Syntax

``` s
tssynth Y [if] [in], trunit(#) trperiod(#) ///
                     [m(#) tssc_reps(#) tssc_seed(#) tssc_level(#) ///
                     method(type) vce(vcetype [suboptions]) louo graph]
```

- `trunit(#)` indicates the unit number of the treated unit. The unit variable must be declared in the `xtset` command. Only one treated unit can be specified.
- `trperiod(#)` indicates the treatment period. The time variable must be declared in the `xtset` command.
- `m(#)` sets the subsample size in the restriction tests. As a rule of thumb, when the number of pre-treatment periods ($T_0$) is large (for example $T_0 = 80$), `m()` can be selected between $T_0/4$ and $T_0$. Otherwise, a range between $T_0/2$ and $T_0$ is appropriate. The default is `m(T_0)`.
- `tssc_reps(#)` sets the number of subsampling replications in the restriction tests. The default is `tssc_reps(500)`.
- `tssc_seed(#)` sets the random-number seed for reproducibility of the subsampling procedure. The default is `tssc_seed(12345)`.
- `tssc_level(#)` specifies the confidence level for the restriction tests. The default is 95 (i.e., 95%).
- `method(type)` specifies the estimation method. The available options are `sc` for conventional synthetic control, `msca` for synthetic control with an intercept, `mscb` for synthetic control without an adding-up constraint, and `mscc` for synthetic control with an intercept and without an adding-up constraint. If this option is specified, the restriction tests are bypassed.
- `vce(vcetype [suboptions])` specifies how p-values are computed. Currently, `placebo` is the only available `vcetype`, following Abadie et al. (2010). The optional `onesided` and `stand` suboptions determine how p-values are calculated. If `onesided` is specified, one-sided p-values are reported. If `stand` is specified, standardized p-values are calculated following Galiani and Quistorff (2018). These options can be specified together or separately.
- `louo` specifies a leave-one-unit-out robustness test following Abadie et al. (2015). In each iteration, it excludes a unit with a non-zero weight and then re-estimates the synthetic control to determine whether the results are sensitive to the exclusion of a particular unit.
- `graph` indicates whether to display the actual and synthetic outcome paths, the gap between them, placebo gaps, and leave-one-unit-out graphs.

## Examples

### [Example 1] Implementing the Restriction Tests of Li and Shankar (2024)

``` stata
use "https://raw.githubusercontent.com/firouzima/tssynth/master/data/mock_data.dta", clear

xtset unit time

tssynth outcome, trunit(0) trperiod(77) graph

local mygraphs predgraph gapgraph

graph combine `mygraphs', cols(1) altshrink
graph export mock_graph.png, width(1600) height(1000) replace
```

The command returns the following results:

```         
                             Two-Step Synthetic Control
------------------------------------------------------------------------------------
                Subsample size          76
      Subsampling replications         500
              Confidence level        95.0%
------------------------------------------------------------------------------------
              Restriction test    Statistic       Lower       Upper        Decision
------------------------------------------------------------------------------------
            Joint restrictions        19.69        0.05        8.02        Rejected
         Adding-up restriction     400.0837        0.01      130.12        Rejected
    Zero-intercept restriction   16182.3869      441.19  2943710.51    Not rejected
------------------------------------------------------------------------------------
                Selected model                                                 mscb
------------------------------------------------------------------------------------
All coefficients are uniquely identified.
 
                            Synthetic Control Estimation
------------------------------------------------------------------------------------
                   Outcome :      outcome              Treated Unit :            0
            Treatment Time :           77                    Method :         mscb
------------------------------------------------------------------------------------
   Number of Control Units =           10     Pre-treatment Periods =           76
       Pre-treatment RMSPE =      434.448                 R-squared =       0.8444
                 Intercept =        0.000
------------------------------------------------------------------------------------
 
                          Period-specific Treatment Effects
------------------------------------------------------------------------------------
   Period      Effect   Std. Err.       t          p-value      [95% conf. interval]
------------------------------------------------------------------------------------
       77     498.093           .       .                .                         .
       78     173.824           .       .                .                         .
       79    -655.998           .       .                .                         .
       80    1242.705           .       .                .                         .
       81     335.824           .       .                .                         .
       82    2182.901           .       .                .                         .
       83     857.823           .       .                .                         .
       84     461.840           .       .                .                         .
       85    1276.250           .       .                .                         .
       86     427.057           .       .                .                         .
       87    1028.949           .       .                .                         .
       88    1905.395           .       .                .                         .
       89     -24.628           .       .                .                         .
       90    1127.681           .       .                .                         .
       91     249.898           .       .                .                         .
       92     594.025           .       .                .                         .
       93    3121.771           .       .                .                         .
       94    2881.033           .       .                .                         .
       95    1716.465           .       .                .                         .
       96    2468.791           .       .                .                         .
       97    2402.138           .       .                .                         .
       98    3241.586           .       .                .                         .
       99    1889.983           .       .                .                         .
      100     608.079           .       .                .                         .
      101    -154.982           .       .                .                         .
      102    1663.926           .       .                .                         .
      103    -789.630           .       .                .                         .
      104     643.719           .       .                .                         .
      105    -524.016           .       .                .                         .
      106     106.050           .       .                .                         .
      107    1785.607           .       .                .                         .
      108    2182.409           .       .                .                         .
      109    1715.925           .       .                .                         .
      110    1846.519           .       .                .                         .
------------------------------------------------------------------------------------
  Average    1131.971           .       .                .                         .
------------------------------------------------------------------------------------
 
                               Estimated Donor Weights
------------------------------------------------------------------------------------
   Unit            Weight      Unit            Weight      Unit              Weight
------------------------------------------------------------------------------------
   1               0.458       2               0.000       3                 0.000  
   4               0.689       5               0.000       6                 0.000  
   7               0.379       8               1.080       9                 0.000  
   10              0.722   
------------------------------------------------------------------------------------
                                                           Sum of Weights    3.329  
------------------------------------------------------------------------------------
```

![](https://raw.githubusercontent.com/Firouzima/tssynth/refs/heads/main/Examples/mock_graph.png)

### [Example 2] Estimating Treatment Effects Using Alternative SC Variants

``` stata
local methods sc msca mscb mscc

foreach m of local methods {
    qui tssynth outcome, trunit(0) trperiod(77) method(`m')
    di as text "`m': " as result %12.5f e(ATT)
}
```

Result:

```         
sc:     2704.17900
msca:   2192.79458
mscb:   1131.97094
mscc:   1149.92912
```

The ATT estimates from `tssynth` are compared to those obtained via the original MATLAB code of Li and Shankar (2024) in the table below.

| Method | Stata (`tssynth`) |     MATLAB | Difference |
|:-------|------------------:|-----------:|-----------:|
| SC     |        2704.17900 | 2704.17333 |    0.00567 |
| MSCa   |        2192.79458 | 2192.79461 |   -0.00003 |
| MSCb   |        1131.97094 | 1131.97080 |    0.00014 |
| MSCc   |        1149.92912 | 1149.92927 |   -0.00015 |

### [Example 3] German Reunification Provided by Francis (2025)

This example uses the dataset from Francis's (2025) replication of Abadie et al. (2015).

``` stata
use "https://raw.githubusercontent.com/firouzima/tssynth/master/data/repgermany_wdi2002.dta", clear

xtset country_id year

tssynth gdp, trunit(17) trperiod(1990) vce(placebo stand) tssc_reps(1000) ///
             louo graph

local mygraphs predgraph louograph gapgraph placebograph

graph combine `mygraphs', cols(2) altshrink
graph export germany_graph.png, width(1600) height(1000) replace
```

Output:

```         
                             Two-Step Synthetic Control
------------------------------------------------------------------------------------
                Subsample size          30
      Subsampling replications        1000
              Confidence level        95.0%
------------------------------------------------------------------------------------
              Restriction test    Statistic       Lower       Upper        Decision
------------------------------------------------------------------------------------
            Joint restrictions        11.85        0.04        9.13        Rejected
         Adding-up restriction       0.0853        0.00        0.18    Not rejected
    Zero-intercept restriction                                           Not tested
------------------------------------------------------------------------------------
                Selected model                                                 msca
------------------------------------------------------------------------------------
All coefficients are uniquely identified.
Running placebos: Australia... Austria... Belgium... Denmark... France... Greece... Italy... Japan... Netherlands... New Zealand... Norway... Portugal... Spain... Switz
> erland... UK... USA... 
Running leave-one-unit-out: Australia... Austria... Greece... Italy... New Zealand... Norway... UK... USA... 
 
                            Synthetic Control Estimation
------------------------------------------------------------------------------------
                   Outcome :          gdp              Treated Unit : West Germany
            Treatment Time :         1990                    Method :         msca
------------------------------------------------------------------------------------
   Number of Control Units =           16     Pre-treatment Periods =           30
       Pre-treatment RMSPE =      152.425                 R-squared =       0.9985
                 Intercept =     1893.100
------------------------------------------------------------------------------------
 
                          Period-specific Treatment Effects
------------------------------------------------------------------------------------
   Period      Effect   Std. Err.       t   p-value (std.)      [95% conf. interval]
------------------------------------------------------------------------------------
     1990     501.248           .       .           0.1176                         .
     1991    1190.190           .       .           0.0588                         .
     1992    1011.252           .       .           0.0588                         .
     1993     111.803           .       .           0.7647                         .
     1994    -259.930           .       .           0.5294                         .
     1995    -770.802           .       .           0.1765                         .
     1996   -1232.313           .       .           0.1176                         .
     1997   -1610.119           .       .           0.1176                         .
     1998   -1691.024           .       .           0.1176                         .
     1999   -1806.905           .       .           0.1176                         .
     2000   -1917.126           .       .           0.1176                         .
     2001   -1984.158           .       .           0.1176                         .
     2002   -2518.442           .       .           0.0588                         .
     2003   -3113.711           .       .           0.0588                         .
------------------------------------------------------------------------------------
  Average   -1006.431           .       .           0.1765                         .
------------------------------------------------------------------------------------
 
                               Estimated Donor Weights
------------------------------------------------------------------------------------
   Unit            Weight      Unit            Weight      Unit              Weight
------------------------------------------------------------------------------------
   Australia       0.032       Austria         0.203       Belgium           0.000  
   Denmark         0.000       France          0.000       Greece            0.131  
   Italy           0.228       Japan           0.000       Netherlands       0.000  
   New Zealand     0.015       Norway          0.174       Portugal          0.000  
   Spain           0.000       Switzerland     0.000       UK                0.188  
   USA             0.029   
------------------------------------------------------------------------------------
                                                           Sum of Weights    1.000  
------------------------------------------------------------------------------------
 
                            Leave-One-Unit-Out Robustness
------------------------------------------------------------------------------------
                   Dropped Unit                       ATT                 Pre-RMSPE
------------------------------------------------------------------------------------
                       Baseline                 -1006.431                   152.425
------------------------------------------------------------------------------------
                      Australia                  -940.344                   152.696
                        Austria                  -818.101                   157.382
                         Greece                 -1336.405                   163.542
                          Italy                 -1365.008                   158.559
                    New Zealand                 -1050.142                   152.715
                         Norway                  -999.586                   169.561
                             UK                 -1117.805                   164.716
                            USA                  -977.856                   152.805
------------------------------------------------------------------------------------
```

![](https://raw.githubusercontent.com/Firouzima/tssynth/refs/heads/main/Examples/germany_graph.png)

## References

Abadie, A., A. Diamond, and J. Hainmueller (2010). "Synthetic Control Methods for Comparative Case Studies: Estimating the Effect of California's Tobacco Control Program." *Journal of the American Statistical Association*, 105(490), 493–505. <https://doi.org/10.1198/jasa.2009.ap08746>

Abadie, A., A. Diamond, and J. Hainmueller (2015). "Comparative Politics and the Synthetic Control Method." *American Journal of Political Science*, 59(2), 495–510. <https://doi.org/10.1111/ajps.12116>

Francis, J. (2025). "A Replication of 'Comparative Politics and the Synthetic Control Method' by Abadie et al. (2015)." *I4R Discussion Paper Series*, No. 271. Institute for Replication. <https://www.econstor.eu/handle/10419/330835>

Galiani, S., and B. Quistorff (2018). "The Synth_Runner Package: Utilities to Automate Synthetic Control Estimation Using Synth." *The Stata Journal*, 18(1), 95–115. <https://doi.org/10.1177/1536867X1801700404>

Li, K. T., and V. Shankar (2024). "A Two-Step Synthetic Control Approach for Estimating Causal Effects of Marketing Events." *Management Science*. <https://doi.org/10.1287/mnsc.2023.4878>
