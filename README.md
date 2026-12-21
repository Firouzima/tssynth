![Stata](https://img.shields.io/badge/Stata-2025-green)

# tssynth -- Two-step Synthetic Control for Stata

This Stata command implements the two-step synthetic control method of Li and Shankar (2024). It also offers a suite of inference and robustness tests and graphical outputs of the results.

To install tssynth in Stata, use `net install` command:

``` s
net install tssynth, from("https://raw.githubusercontent.com/firouzima/tssynth/master") replace
```

## Syntax

``` s
tssynth Y [if] [in], trunit(#) trperiod(#) [m(#) tssc_reps(#) tssc_seed(#) tssc_level(#) method(type) vce(vcetype [, options])]
```

- `trunit(#)` indicates the unit number of the treated unit. The unit variable must be declared in the `xtset` command. Only one treated unit can be specified.
- `trperiod(#)` indicates the treatment period. The time variable must be declared in the `xtset` command.
- `m(#)` sets the subsample size in the restriction test. As a rule of thumb, when the number of pre-treatment periods ($T_0$) is large (for example $T_0 = 80$), `m()` can be selected between $T_0/4$ and $T_0$. Otherwise, a range between $T_0/2$ to $T_0$ is appropriate. The default is `m(T_0)`.
- `tssc_reps(#)` sets the number of subsampling replications in the restriction tests. The default is `tssc_reps(500)`.
- `tssc_seed(#)` sets the random-number seed for reproducibility of the subsampling procedure.
- `tssc_level(#)` specifies the significance level for the restriction tests. The default is 0.95.
- `method(type)` specifies the estimation method. The available options are `sc` for conventional synthetic control, `msca` for synthetic control with an intercept, `mscb` for synthetic control without an adding-up constraint, and `mscc` for synthetic control with an intercept and without an adding-up constraint. If specified, the restriction test is bypassed.
- `vce(vcetype, [options])` Currently, `placebo` is the only available `vcetype`, following Abadie et al. (2010). The optional `onesided` and `stand` suboptions determine how p-values are calculated. If `onesided` is specified, one-sided p-values are reported. If `stand` is specified, standardized p-values are calculated following Galiani and Quistorff (2018). These options can be specified together or separately.

Running an example

``` s
use "https://raw.githubusercontent.com/firouzima/tssynth/master/data/data.dta", clear

xtset unit time

tssynth outcome, trunit(0) trperiod(77)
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
   Period      Effect   Std. Err.       t        P > |t|      [95% conf. interval]
------------------------------------------------------------------------------------
       77     498.093           .       .              .                         .
       78     173.824           .       .              .                         .
       79    -655.998           .       .              .                         .
       80    1242.705           .       .              .                         .
       81     335.824           .       .              .                         .
       82    2182.901           .       .              .                         .
       83     857.823           .       .              .                         .
       84     461.840           .       .              .                         .
       85    1276.250           .       .              .                         .
       86     427.057           .       .              .                         .
       87    1028.949           .       .              .                         .
       88    1905.395           .       .              .                         .
       89     -24.628           .       .              .                         .
       90    1127.681           .       .              .                         .
       91     249.898           .       .              .                         .
       92     594.025           .       .              .                         .
       93    3121.771           .       .              .                         .
       94    2881.033           .       .              .                         .
       95    1716.465           .       .              .                         .
       96    2468.791           .       .              .                         .
       97    2402.138           .       .              .                         .
       98    3241.586           .       .              .                         .
       99    1889.983           .       .              .                         .
      100     608.079           .       .              .                         .
      101    -154.982           .       .              .                         .
      102    1663.926           .       .              .                         .
      103    -789.630           .       .              .                         .
      104     643.719           .       .              .                         .
      105    -524.016           .       .              .                         .
      106     106.050           .       .              .                         .
      107    1785.607           .       .              .                         .
      108    2182.409           .       .              .                         .
      109    1715.925           .       .              .                         .
      110    1846.519           .       .              .                         .
------------------------------------------------------------------------------------
  Average    1131.971           .       .              .                         .
------------------------------------------------------------------------------------
                               Estimated Donor Weights
------------------------------------------------------------------------------------
   Unit            Weight      Unit            Weight      Unit              Weight
------------------------------------------------------------------------------------
   _1              0.458       _2              0.000       _3                0.000  
   _4              0.689       _5              0.000       _6                0.000  
   _7              0.379       _8              1.080       _9                0.000  
   _10             0.722                       .                             .      
------------------------------------------------------------------------------------
                                                           Sum of Weights    3.329  
------------------------------------------------------------------------------------
```

### References

Li, K. T., and V. Shankar (2024). "A Two-Step Synthetic Control Approach for Estimating Causal Effects of Marketing Events." *Management Science*. <https://doi.org/10.1287/mnsc.2023.4878>

Abadie, A., A. Diamond, and J. Hainmueller (2010). "Synthetic Control Methods for Comparative Case Studies: Estimating the Effect of California's Tobacco Control Program." *Journal of the American Statistical Association*, 105(490), 493–505. <https://doi.org/10.1198/jasa.2009.ap08746>

Galiani, S., and B. Quistorff (2018). "The Synth_Runner Package: Utilities to Automate Synthetic Control Estimation Using Synth." *The Stata Journal*, 18(1), 95–115. <https://doi.org/10.1177/1536867X1801700404>
