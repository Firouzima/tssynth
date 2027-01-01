*! tssynth: Two-Step Synthetic Control
*! Version 0.2.1 January 1, 2027
*! Author: Mohammadamin Firouzi
*! firouzima@ut.ac.ir
*! tssynth GitHub repository: https://github.com/Firouzima/tssynth

/*
Versions
0.1.0 Dec 21, 2026: Initial version of tssynth
0.2.0 Dec 28, 2026: Added a leave-one-unit-out robustness test, graphs, and
                    fixed several minor bugs
0.2.1 Jan 01, 2027: Removed default seed from tssc_seed()
*/

program define tssynth, eclass
    version 19.0 // I have not tested on the earlier versions.

    syntax varname(numeric) [if] [in], TRUnit(integer) TRPeriod(integer) ///
        [METHOD(string) M(integer 0) tssc_reps(integer 500) ///
         tssc_level(real 95) tssc_seed(numlist integer >0 max=1) ///
         VCE(string) GRAPH LOUO]
		 
	marksample touse, novarlist
	
    local outcome "`varlist'"
	
//------------------------------------------------------------------------------
//                             Check erros
//------------------------------------------------------------------------------

    // Validate placebo inference options
    local vce = lower(strtrim("`vce'"))

    local vce_type : word 1 of `vce'
    local onesided_flag 0
    local stand_flag 0

    if "`vce'" != "" {

        if "`vce_type'" != "placebo" {
            display as error ///
                "vce() must be placebo."
            exit 198
        }

        local n_vce : word count `vce'

        if `n_vce' > 1 {
            forvalues i = 2/`n_vce' {

                local opt : word `i' of `vce'

                if "`opt'" == "onesided" {
                    if `onesided_flag' == 1 {
                        display as error ///
                            "onesided may only be specified once in vce()."
                        exit 198
                    }
                    local onesided_flag 1
                }
                else if "`opt'" == "stand" {
                    if `stand_flag' == 1 {
                        display as error ///
                            "stand may only be specified once in vce()."
                        exit 198
                    }
                    local stand_flag 1
                }
                else {
                    display as error ///
                        "Invalid vce() option: `opt'."
                    exit 198
                }
            }
        }
    }

    // Determine whether automatic model selection is requested
	local method = lower(strtrim("`method'"))
    local automatic 0

    if "`method'" == "" {
        local automatic 1
    }

    // Check whether panel is declared
    capture quietly xtset

    if _rc {
        display as error "Data must be xtset before using tssynth."
        exit 459
    }

    local unitvar "`r(panelvar)'"
    local timevar "`r(timevar)'"

    if "`unitvar'" == "" | "`timevar'" == "" {
        display as error "Both panel and time variables must be declared."
        exit 459
    }

    local timefmt : format `timevar'
    local vallabel : value label `unitvar'
    local treated_label "`trunit'"

    if "`vallabel'" != "" {
        local treated_label : label `vallabel' `trunit'
        if "`treated_label'" == "" local treated_label "`trunit'"
    }

    quietly count if `touse' & (missing(`unitvar') | missing(`timevar'))
    if r(N) > 0 {
        display as error "Panel and time variables must not contain missing values."
        exit 459
    }

    // Check method when directly specified
    if `automatic' == 0 {

        if "`method'" == "sc" {
            local adding 1
            local intercept 0
        }
        else if "`method'" == "msca" {
            local adding 1
            local intercept 1
        }
        else if "`method'" == "mscb" {
            local adding 0
            local intercept 0
        }
        else if "`method'" == "mscc" {
            local adding 0
            local intercept 1
        }
        else {
            display as error ///
                "Invalid method. Choose sc, msca, mscb, or mscc."
            exit 198
        }
    }

    // Check unique unit-time observations
	tempvar unit_time_count
	bysort `unitvar' `timevar': egen long `unit_time_count' = total(`touse')
	quietly count if `touse' & `unit_time_count' > 1

	if r(N) > 0 {
		display as error ///
			"Each unit must have only one observation per time period."
		exit 459
	}

    // Check missing outcome values
    quietly count if `touse' & missing(`outcome')

    if r(N) > 0 {
        display as error ///
            "The outcome variable includes missing observations."
        exit 459
    }

    // Identify treated unit
    quietly count if `touse' & `unitvar' == `trunit'

    if r(N) == 0 {
        display as error "Treated unit not found."
        exit 459
    }

    // Check that the treatment period exists for the treated unit
    quietly count if `touse' & `unitvar' == `trunit' & `timevar' == `trperiod'

    if r(N) == 0 {
        display as error ///
            "Treatment period not found for the treated unit."
        exit 459
    }

    // Check pre-treatment observations
    quietly count if `touse' & `unitvar' == `trunit' & `timevar' < `trperiod'

    if r(N) == 0 {
        display as error ///
            "No pre-treatment observations for the treated unit."
        exit 459
    }

    // Identify control units
    quietly levelsof `unitvar' if ///
        `touse' & !missing(`unitvar') & `unitvar' != `trunit', local(donors)

    local J : word count `donors'

    if `J' == 0 {
        display as error "No donor units available."
        exit 459
    }

    // Check balanced panel
    quietly levelsof `timevar' if `touse', local(periods)
    local T : word count `periods'

    quietly levelsof `unitvar' if `touse', local(units)
    local N_units : word count `units'

    tempvar unit_count time_count
    bysort `unitvar': egen long `unit_count' = total(`touse')
    bysort `timevar': egen long `time_count' = total(`touse')

    quietly count if `touse' & (`unit_count' != `T' | `time_count' != `N_units')
    if r(N) > 0 {
        display as error "Panel must be strongly balanced."
        exit 459
    }
	
	assert `unit_count' == `T' if `touse'
	assert `time_count' == `N_units' if `touse'

    // Count pre-treatment periods
    quietly count if `touse' & `unitvar' == `trunit' & `timevar' < `trperiod'
    local T0 = r(N)

//------------------------------------------------------------------------------
//                                Prepare data
// -----------------------------------------------------------------------------

    preserve
	
		qui keep if `touse'

        tempvar y uid

        generate double `y' = `outcome'
        egen long `uid' = group(`unitvar')

        quietly levelsof `uid' if `unitvar' == `trunit', ///
            local(treatedindex)

        quietly levelsof `uid' if `unitvar' != `trunit', ///
            local(donorindices)

        // Prepare donor labels
        local donorlabels
        local vallabel : value label `unitvar'
        local d_idx = 0

        foreach id of local donors {
            local ++d_idx
            if "`vallabel'" != "" {
                local cname : label `vallabel' `id'
                if `"`cname'"' == "" local cname "`id'"
            }
            else {
                local cname "`id'"
            }

            local donor_disp_`d_idx' `"`cname'"'
            local cname = strtoname(`"`cname'"')
            local donorlabels `donorlabels' `cname'
        }

        // Reshape long data into wide format
        keep `timevar' `uid' `y'
        quietly reshape wide `y', i(`timevar') j(`uid')
        sort `timevar'

        // Identify treated and donor outcomes
        local treated_y "`y'`treatedindex'"
        local donorvars

        foreach id of local donorindices {
            local donorvars `donorvars' `y'`id'
        }

        // Construct matrices
        tempname Ymat Xmat TIMEmat

        mkmat `treated_y', matrix(`Ymat')
        mkmat `donorvars', matrix(`Xmat')
        mkmat `timevar', matrix(`TIMEmat')

//------------------------------------------------------------------------------
//              Automatic model selection using restriction tests
//------------------------------------------------------------------------------

        if `automatic' == 1 {

            // Validate TSSC options

            if `tssc_level' <= 0 | `tssc_level' >= 100 {
                display as error ///
                    "tssc_level() must be between 0 and 100."
                exit 198
            }

            // Determine subsample size
            if `m' == 0 {
                local m = floor(`T0')
            }

            if `m' < 2 | `m' > `T0' {
                display as error ///
                    "m() must be between 2 and the number of pre-treatment periods."
                exit 198
            }

            // Initialize random seed only if specified
            if "`tssc_seed'" != "" {
                set seed `tssc_seed'
            }

            // Estimate unrestricted MSC(c) on the full sample
            tempname W0 ALPHA0 YHAT0 RES0 RMSPE0 PG0 UNIQUE0 SUMW0

            quietly mata: tssynth_estimate( ///
                "`Ymat'", "`Xmat'", `T0', ///
                0, 1, ///
                "`W0'", "`ALPHA0'", ///
                "`YHAT0'", "`RES0'", ///
                "`RMSPE0'", "`PG0'", "`UNIQUE0'")

            local alpha0 = scalar(`ALPHA0')

            mata: st_numscalar("`SUMW0'", sum(st_matrix("`W0'")))

            local sumw0 = scalar(`SUMW0')

            // Run subsampling procedure
            tempname SIM CRIT VMAT

            mata: tssc_subsample( ///
                "`Ymat'", "`Xmat'", `T0', `m', `tssc_reps', ///
                `alpha0', `sumw0', `tssc_level', ///
                "`SIM'", "`CRIT'", "`VMAT'")

            // Retrieve test statistics
            local joint_stat = el(`CRIT',1,1)
            local joint_low  = el(`CRIT',1,2)
            local joint_high = el(`CRIT',1,3)
            local joint_rej  = el(`CRIT',1,4)

            local add_stat = el(`CRIT',2,1)
            local add_low  = el(`CRIT',2,2)
            local add_high = el(`CRIT',2,3)
            local add_rej  = el(`CRIT',2,4)

            local int_stat = el(`CRIT',3,1)
            local int_low  = el(`CRIT',3,2)
            local int_high = el(`CRIT',3,3)
            local int_rej  = el(`CRIT',3,4)

//------------------------------------------------------------------------------
//                      Sequential model selection
//------------------------------------------------------------------------------

            local method "mscc"

            local add_tested = 0
            local int_tested = 0

            if `joint_rej' == 0 {
                local method "sc"
            }
            else {
                local add_tested = 1

                if `add_rej' == 0 {
                    local method "msca"
                }
                else {
                    local int_tested = 1

                    if `int_rej' == 0 {
                        local method "mscb"
                    }
                }
            }

//------------------------------------------------------------------------------
//                     Display restriction tests results
//------------------------------------------------------------------------------

        display " "

        local heading "Two-Step Synthetic Control"
        local start = floor((85 - length("`heading'")) / 2) + 1

        display as yellow _col(`start') "{bf:`heading'}"
        display as yellow "{hline 85}"

        display as text %30s "Subsample size" ///
            as result %12.0f `m'

        display as text %30s "Subsampling replications" ///
            as result %12.0f `tssc_reps'

        display as text %30s "Confidence level" ///
            as result %12.1f `tssc_level' "%"

        display as yellow "{hline 85}"

        display as text ///
            %30s "Restriction test" ///
            %13s "Statistic" ///
            %12s "Lower" ///
            %12s "Upper" ///
            %16s "Decision"

        display as yellow "{hline 85}"

        // Joint restrictions
        local decision "Not rejected"
        if `joint_rej' == 1 local decision "Rejected"

        display as text ///
            %30s "Joint restrictions" ///
            as result %13.2f `joint_stat' ///
            %12.2f `joint_low' ///
            %12.2f `joint_high' ///
            %16s "`decision'"

        // Adding-up restriction
        if `add_tested' == 1 {

            local decision "Not rejected"
            if `add_rej' == 1 local decision "Rejected"

            display as text ///
                %30s "Adding-up restriction" ///
                as result %13.4f `add_stat' ///
                %12.2f `add_low' ///
                %12.2f `add_high' ///
                %16s "`decision'"
        }
        else {
            display as text ///
                %30s "Adding-up restriction" ///
                %13s "" %12s "" %12s "" ///
                %16s "Not tested"
        }

        // Zero-intercept restriction
        if `int_tested' == 1 {

            local decision "Not rejected"
            if `int_rej' == 1 local decision "Rejected"

            display as text ///
                %30s "Zero-intercept restriction" ///
                as result %13.4f `int_stat' ///
                %12.2f `int_low' ///
                %12.2f `int_high' ///
                %16s "`decision'"
        }
        else {
            display as text ///
                %30s "Zero-intercept restriction" ///
                %13s "" %12s "" %12s "" ///
                %16s "Not tested"
        }

        display as yellow "{hline 85}"

        display as text %30s "Selected model" ///
            as result %53s "`method'"

        display as yellow "{hline 85}"
        }

//------------------------------------------------------------------------------
//                          Set method constraints
//------------------------------------------------------------------------------

        if "`method'" == "sc" {
            local adding 1
            local intercept 0
        }
        else if "`method'" == "msca" {
            local adding 1
            local intercept 1
        }
        else if "`method'" == "mscb" {
            local adding 0
            local intercept 0
        }
        else if "`method'" == "mscc" {
            local adding 0
            local intercept 1
        }

//------------------------------------------------------------------------------
//                  Estimate selected synthetic control model
//------------------------------------------------------------------------------

        tempname Wmat ALPHA Yhatmat DIFmat RMSPEsc PGsc UNIQUEsc

        mata: tssynth_estimate("`Ymat'", "`Xmat'", `T0', ///
            `adding', `intercept', "`Wmat'", "`ALPHA'", ///
            "`Yhatmat'", "`DIFmat'", "`RMSPEsc'", ///
            "`PGsc'", "`UNIQUEsc'")

        matrix rownames `Wmat' = `donorlabels'

        // In-space placebo inference
        if "`vce_type'" == "placebo" {

            tempname Yallmat Pplac Pavg Pgap

            // Combine actual treated outcome and donor outcomes
            matrix `Yallmat' = `Ymat', `Xmat'

            // Estimate placebo models and calculate p-values
            mata: tssynth_placebo_p( ///
                "`Yallmat'", `T0', `adding', `intercept', ///
                "`DIFmat'", "`RMSPEsc'", ///
                `onesided_flag', `stand_flag', ///
                "donor_disp_", "`Pplac'", "`Pavg'", "`Pgap'")

            matrix colnames `Pgap' = `donorlabels'
        }

        // Leave-one-unit-out robustness
        local n_louo 0
        local louo_donors ""
		local louo_idx ""

        if "`louo'" != "" {
            tempname LOUOyhat LOUOdif LOUOsum Nlouo

            mata: tssynth_louo( ///
                "`Ymat'", "`Xmat'", "`Wmat'", `T0', ///
                `adding', `intercept', 1e-4, ///
                "donorlabels", "donor_disp_", "`LOUOyhat'", "`LOUOdif'", ///
                "`LOUOsum'", "`Nlouo'", "louo_donors", "louo_idx")

            local n_louo = scalar(`Nlouo')

            if `n_louo' > 0 {
                matrix rownames `LOUOsum'  = `louo_donors'
                matrix colnames `LOUOsum'  = ATT RMSPE
                matrix colnames `LOUOyhat' = `louo_donors'
                matrix colnames `LOUOdif'  = `louo_donors'
            }
        }

    restore

//------------------------------------------------------------------------------
//                  Calculate the average post-treatment gap
//------------------------------------------------------------------------------

    tempname ATTsc

    local T1 0
    scalar `ATTsc' = 0

    forvalues i = 1/`T' {
        if el(matrix(`TIMEmat'), `i', 1) >= `trperiod' {
            scalar `ATTsc' = scalar(`ATTsc') + ///
                el(matrix(`DIFmat'), `i', 1)

            local T1 = `T1' + 1
        }
    }

    if `T1' == 0 {
        display as error "No post-treatment observations are available."
        exit 459
    }

    scalar `ATTsc' = scalar(`ATTsc') / `T1'

//------------------------------------------------------------------------------
//                      Calculate pre-treatment R-squared
//------------------------------------------------------------------------------

    tempname R2sc RSSsc TSSsc Ymeansc

    scalar `RSSsc' = 0
    scalar `TSSsc' = 0
    scalar `Ymeansc' = 0

    // Calculate treated unit's pre-treatment mean
    forvalues i = 1/`T0' {
        scalar `Ymeansc' = scalar(`Ymeansc') + ///
            el(matrix(`Ymat'), `i', 1)
    }

    scalar `Ymeansc' = scalar(`Ymeansc') / `T0'

    // Calculate RSS and TSS
    forvalues i = 1/`T0' {
        scalar `RSSsc' = scalar(`RSSsc') + ///
            (el(matrix(`Ymat'), `i', 1) - ///
             el(matrix(`Yhatmat'), `i', 1))^2

        scalar `TSSsc' = scalar(`TSSsc') + ///
            (el(matrix(`Ymat'), `i', 1) - ///
             scalar(`Ymeansc'))^2
    }

    // Calculate R-squared
    if scalar(`TSSsc') > 0 {
        scalar `R2sc' = 1 - scalar(`RSSsc') / scalar(`TSSsc')
    }
    else {
        scalar `R2sc' = .
    }

//------------------------------------------------------------------------------
//                         Store estimation results
//------------------------------------------------------------------------------

    ereturn clear

	ereturn matrix Y = `Ymat'
    ereturn matrix Y_synthetic = `Yhatmat'
    ereturn matrix difference = `DIFmat'
    ereturn matrix W = `Wmat'
    ereturn matrix time = `TIMEmat'

    ereturn scalar alpha = `ALPHA'
    ereturn scalar RMSPE = `RMSPEsc'
    ereturn scalar R2 = scalar(`R2sc')
    ereturn scalar ATT = scalar(`ATTsc')
    ereturn scalar weights_unique = scalar(`UNIQUEsc')

    ereturn local cmd "tssynth"
    ereturn local depvar "`outcome'"
    ereturn local method "`method'"
    ereturn local unitvar "`unitvar'"
    ereturn local timevar "`timevar'"
    ereturn local trunit "`trunit'"
    ereturn local trperiod "`trperiod'"
    ereturn local donor_ids "`donors'"

    if "`vce_type'" == "placebo" {
        ereturn matrix placebo_p = `Pplac'
        ereturn matrix placebo_gaps = `Pgap'
        ereturn scalar placebo_p_avg = `Pavg'
        ereturn local vce "placebo"
        ereturn scalar placebo_onesided = `onesided_flag'
        ereturn scalar placebo_standardized = `stand_flag'
    }

    if `automatic' == 1 {

        ereturn scalar tssc_joint_stat = `joint_stat'
        ereturn scalar tssc_joint_lower = `joint_low'
        ereturn scalar tssc_joint_upper = `joint_high'
        ereturn scalar tssc_joint_reject = `joint_rej'

        ereturn scalar tssc_add_stat = `add_stat'
        ereturn scalar tssc_add_lower = `add_low'
        ereturn scalar tssc_add_upper = `add_high'
        ereturn scalar tssc_add_reject = `add_rej'

        ereturn scalar tssc_int_stat = `int_stat'
        ereturn scalar tssc_int_lower = `int_low'
        ereturn scalar tssc_int_upper = `int_high'
        ereturn scalar tssc_int_reject = `int_rej'

        ereturn scalar tssc_m = `m'
        ereturn scalar tssc_reps = `tssc_reps'
        ereturn scalar tssc_level = `tssc_level'
    }

    if "`louo'" != "" {
        ereturn scalar louo_n = `n_louo'
        ereturn local louo_donors "`louo_donors'"

        if `n_louo' > 0 {
            ereturn matrix louo_summary     = `LOUOsum'
            ereturn matrix louo_Y_synthetic = `LOUOyhat'
            ereturn matrix louo_difference  = `LOUOdif'
        }
    }

//------------------------------------------------------------------------------
//                               Generate graphs
//------------------------------------------------------------------------------
	
	if "`graph'" != "" {
    preserve
        clear
        tempname plotmat
        matrix `plotmat' = e(time), e(Y), e(Y_synthetic), e(difference)
        matrix colnames `plotmat' = _tss_time _tss_actual _tss_synth _tss_gap
        quietly svmat double `plotmat', names(col)

        format _tss_time `timefmt'

        // Plot actual vs. synthetic outcome
        twoway ///
            (line _tss_actual _tss_time, lcolor(black) lpattern(solid) lwidth(medium)) ///
            (line _tss_synth  _tss_time, lcolor(gs8) lpattern(dash) lwidth(medium)), ///
            xline(`trperiod', lcolor(gs8) lpattern(dash)) ///
            xtitle("`timevar'", margin(t+2)) ///
            ytitle("`outcome'", margin(r+2)) ///
            legend(order(1 "Actual" 2 "Synthetic") rows(2) position(11) ///
                   ring(0) size(small) region(lcolor(black) lwidth(thin) ///
                   fcolor(white))) ///
            scheme(s1mono) name(predgraph, replace)

        // Treatment Effect Gap
        twoway ///
            (line _tss_gap _tss_time, lcolor(black) lwidth(medium)), ///
            yline(0, lcolor(gs8) lpattern(dash)) ///
            xline(`trperiod', lcolor(gs8) lpattern(dash)) ///
            xtitle("`timevar'", margin(t+2)) ///
            ytitle("Gap in `outcome'", margin(r+2)) ///
            legend(off) ///
            scheme(s1mono) name(gapgraph, replace)
			
		// In-space placebo spaghetti plot
        if "`vce_type'" == "placebo" {
            clear
            tempname placmat
            matrix `placmat' = e(time), e(difference), e(placebo_gaps)

            local plac_cols "_tss_time _tss_gap"
            local plac_lines ""

            forvalues j = 1/`J' {
                local plac_cols "`plac_cols' _tss_plac`j'"
                local plac_lines ///
                    "`plac_lines' (line _tss_plac`j' _tss_time, lcolor(gs12) lwidth(thin))"
            }

            matrix colnames `placmat' = `plac_cols'
            quietly svmat double `placmat', names(col)

            format _tss_time `timefmt'

            if `stand_flag' == 1 {
                quietly replace _tss_gap = _tss_gap / e(RMSPE)
                local plac_ytitle "Standardized gap in `outcome'"
            }
            else {
                local plac_ytitle "Gap in `outcome'"
            }

            twoway ///
                `plac_lines' ///
                (line _tss_gap _tss_time, lcolor(black) lpattern(solid) lwidth(medium)), ///
                yline(0, lcolor(gs8) lpattern(dash)) ///
                xline(`trperiod', lcolor(gs8) lpattern(dash)) ///
                xtitle("`timevar'", margin(t+2)) ///
                ytitle("`plac_ytitle'", margin(r+2)) ///
                legend(order(`=`J'+1' "`treated_label'" 1 "Placebos") ///
                       rows(2) position(11) ring(0) size(small) ///
                       region(lcolor(black) lwidth(thin) fcolor(white))) ///
                scheme(s1mono) name(placebograph, replace)
        }

        // Leave-One-Unit-Out trajectories
        if "`louo'" != "" & `n_louo' > 0 {
            clear
            tempname louomat
            matrix `louomat' = e(time), e(Y), e(Y_synthetic), e(louo_Y_synthetic)

            local louo_cols "_tss_time _tss_actual _tss_synth"
            local louo_lines ""

            forvalues k = 1/`n_louo' {
                local louo_cols "`louo_cols' _tss_louo`k'"
                local louo_lines ///
                    "`louo_lines' (line _tss_louo`k' _tss_time, lcolor(gs12) lwidth(thin))"
            }

            matrix colnames `louomat' = `louo_cols'
            quietly svmat double `louomat', names(col)

            format _tss_time `timefmt'

            twoway ///
                `louo_lines' ///
                (line _tss_synth  _tss_time, lcolor(gs8) lpattern(dash) lwidth(medium)) ///
                (line _tss_actual _tss_time, lcolor(black) lpattern(solid) lwidth(medium)), ///
                xline(`trperiod', lcolor(gs8) lpattern(dash)) ///
                xtitle("`timevar'", margin(t+2)) ///
                ytitle("`outcome'", margin(r+2)) ///
                legend(order(`=`n_louo'+2' "Actual" `=`n_louo'+1' "Synthetic" 1 "Leave-one-unit-out") ///
                       rows(3) position(11) ring(0) size(small) ///
                       region(lcolor(black) lwidth(thin) fcolor(white))) ///
                scheme(s1mono) name(louograph, replace)
        }
		
    restore
}

//------------------------------------------------------------------------------
//            Prepare readable labels for the estimation summary
//------------------------------------------------------------------------------

    local trperiod_display = string(`trperiod', "`timefmt'")

    // Display estimation summary
    display " "

    local heading "Synthetic Control Estimation"
    local start = floor((85 - length("`heading'")) / 2) + 1

    display as text _col(`start') "`heading'"
    display as yellow "{hline 85}"

    display as text %26s "Outcome" ///
        as text " : " as result %12s "`outcome'" ///
        as text %26s "Treated Unit" ///
        as text " : " as result %12s "`treated_label'"

    display as text %26s "Treatment Time" ///
        as text " : " as result %12s "`trperiod_display'" ///
        as text %26s "Method" ///
        as text " : " as result %12s "`method'"

    display as yellow "{hline 85}"

    display as text %26s "Number of Control Units" ///
        as text " = " as result %12.0f `J' ///
        as text %26s "Pre-treatment Periods" ///
        as text " = " as result %12.0f `T0'

    display as text %26s "Pre-treatment RMSPE" ///
        as text " = " as result %12.3f scalar(`RMSPEsc') ///
        as text %26s "R-squared" ///
        as text " = " as result %12.4f scalar(`R2sc')

    display as text %26s "Intercept" ///
        as text " = " as result %12.3f scalar(`ALPHA')

    display as yellow "{hline 85}"

    // Display period-specific treatment effects
    display " "

    local heading "Period-specific Treatment Effects"
    local start = floor((85 - length("`heading'")) / 2) + 1

    display as text _col(`start') "`heading'"
    display as yellow "{hline 85}"

    local pheader "p-value"

    if "`vce_type'" == "placebo" {
        local pheader "p-value"

        if `stand_flag' == 1 {
            local pheader "p-value (std.)"
        }
    }

    display as text ///
        %9s "Period" ///
        %12s "Effect" ///
        %12s "Std. Err." ///
        %8s "t" ///
        %17s "`pheader'" ///
        %26s "[95% conf. interval]"

    display as yellow "{hline 85}"

    forvalues i = 1/`T' {
        if el(e(time), `i', 1) >= `trperiod' {

            local period_label = ///
                string(el(e(time), `i', 1), "`timefmt'")

            if "`vce_type'" == "placebo" {
                display as result ///
                    %9s "`period_label'" ///
                    %12.3f el(e(difference), `i', 1) ///
                    %12s "." ///
                    %8s "." ///
                    %17.4f el(e(placebo_p), `i', 1) ///
                    %26s "."
            }
            else {
                display as result ///
                    %9s "`period_label'" ///
                    %12.3f el(e(difference), `i', 1) ///
                    %12s "." ///
                    %8s "." ///
                    %17s "." ///
                    %26s "."
            }
        }
    }

    display as yellow "{hline 85}"

    if "`vce_type'" == "placebo" {

        display as result ///
            %9s "Average" ///
            %12.3f scalar(`ATTsc') ///
            %12s "." ///
            %8s "." ///
            %17.4f e(placebo_p_avg) ///
            %26s "."
    }
    else {

        display as result ///
            %9s "Average" ///
            %12.3f scalar(`ATTsc') ///
            %12s "." ///
            %8s "." ///
            %17s "." ///
            %26s "."
    }

    display as yellow "{hline 85}"

	// Display donor weights
    display " "

    local heading "Estimated Donor Weights"
    local start = floor((85 - length("`heading'")) / 2) + 1

    display as text _col(`start') "`heading'"
    display as yellow "{hline 85}"

    tempname W W_sum
    matrix `W' = e(W)

    local donor_ids "`e(donor_ids)'"
    local n = rowsof(`W')

    matrix `W_sum' = J(1, 1, 0)

    forvalues i = 1/`n' {
        matrix `W_sum'[1,1] = `W_sum'[1,1] + `W'[`i',1]
    }

    display as text ///
        _col(4)  "Unit" _col(20) "Weight" ///
        _col(32) "Unit" _col(48) "Weight" ///
        _col(60) "Unit" _col(78) "Weight"

    display as yellow "{hline 85}"

    forvalues r = 1(3)`n' {
        local id1 : word `r' of `donor_ids'
        local lbl1 "`id1'"
        if "`vallabel'" != "" {
            local lbl1 : label `vallabel' `id1'
            if `"`lbl1'"' == "" local lbl1 "`id1'"
        }
        if ustrlen(`"`lbl1'"') > 14 local lbl1 = usubstr(`"`lbl1'"', 1, 13) + "."

        display as result ///
            _col(4)  %-14s `"`lbl1'"' ///
            _col(20) %-8.3f el(`W', `r', 1) _continue

        if `=`r'+1' <= `n' {
            local id2 : word `=`r'+1' of `donor_ids'
            local lbl2 "`id2'"
            if "`vallabel'" != "" {
                local lbl2 : label `vallabel' `id2'
                if `"`lbl2'"' == "" local lbl2 "`id2'"
            }
            if ustrlen(`"`lbl2'"') > 14 local lbl2 = usubstr(`"`lbl2'"', 1, 13) + "."

            display as result ///
                _col(32) %-14s `"`lbl2'"' ///
                _col(48) %-8.3f el(`W', `=`r'+1', 1) _continue
        }

        if `=`r'+2' <= `n' {
            local id3 : word `=`r'+2' of `donor_ids'
            local lbl3 "`id3'"
            if "`vallabel'" != "" {
                local lbl3 : label `vallabel' `id3'
                if `"`lbl3'"' == "" local lbl3 "`id3'"
            }
            if ustrlen(`"`lbl3'"') > 14 local lbl3 = usubstr(`"`lbl3'"', 1, 13) + "."

            display as result ///
                _col(60) %-14s `"`lbl3'"' ///
                _col(78) %-8.3f el(`W', `=`r'+2', 1) _continue
        }

        display ""
    }

    display as yellow "{hline 85}"

    display as text ///
        _col(60) "Sum of Weights" ///
        _col(78) as result %-8.3f el(`W_sum', 1, 1)

    display as yellow "{hline 85}"

    // Display leave-one-unit-out robustness results
	if "`louo'" != "" {
		display " "

		local heading "Leave-One-Unit-Out Robustness"
		local start = floor((85 - length("`heading'")) / 2) + 1

		display as text _col(`start') "`heading'"
		display as yellow "{hline 85}"

		tempname LOUOtab
		matrix `LOUOtab' = e(louo_summary)

		display as text ///
			%31s "Dropped Unit" ///
			%26s "ATT" ///
			%26s "Pre-RMSPE"

		display as yellow "{hline 85}"

		display as result ///
			%31s "Baseline" ///
			%26.3f scalar(`ATTsc') ///
			%26.3f scalar(`RMSPEsc')

		display as yellow "{hline 85}"

		forvalues k = 1/`n_louo' {
			local idx : word `k' of `louo_idx'
			local did : word `idx' of `donor_ids'
			local lbl "`did'"

			if "`vallabel'" != "" {
				local lbl : label `vallabel' `did'
				if `"`lbl'"' == "" local lbl "`did'"
			}

			if ustrlen(`"`lbl'"') > 31 {
				local lbl = usubstr(`"`lbl'"', 1, 30) + "."
			}

			display as result ///
				%31s `"`lbl'"' ///
				%26.3f el(`LOUOtab', `k', 1) ///
				%26.3f el(`LOUOtab', `k', 2)
		}

		display as yellow "{hline 85}"
    }

end

//******************************************************************************
//                          Mata functions: TSSYNTH
//******************************************************************************

mata:

// Project onto the probability simplex
real colvector tssynth_simplex(real colvector v)
{
    real scalar lo, hi, mid, total, i
    real colvector w

    lo = min(v) - 1
    hi = max(v)

    for (i=1; i<=100; i++) {

        mid = (lo + hi)/2

        w = rowmax((v :- mid, J(rows(v),1,0)))
        total = sum(w)

        if (total > 1) {
            lo = mid
        }
        else {
            hi = mid
        }
    }

    w = rowmax((v :- hi, J(rows(v),1,0)))

    return(w)
}

// Project weights according to the selected constraint
real colvector tssynth_project(real colvector v, real scalar adding)
{
    real colvector w

    if (adding == 1) {
        w = tssynth_simplex(v)
    }
    else {
        w = rowmax((v, J(rows(v),1,0)))
    }

    return(w)
}

// Estimate donor weights using accelerated projected gradient descent
real colvector tssynth_optimize(
    real matrix X,
    real colvector Y,
    real scalar adding,
    string scalar pgname,
    real scalar quiet)
{
    real colvector W, W_new, Z, gradient
    real colvector W_check
    real scalar L, t, t_new, beta
    real scalar iteration, tolerance, change

    // Initial values
    W = J(cols(X), 1, 1/cols(X))
    Z = W
    t = 1

    // Lipschitz constant upper bound
    L = 2 * sum(X:^2)

    if (L <= 0 | missing(L)) {
        errprintf("Invalid optimization problem.\n")
        _error(498)
    }

    tolerance = 1e-8

    // FISTA iterations
    for (iteration=1; iteration<=100000; iteration++) {

        // Gradient evaluated at accelerated point
        gradient = 2 * X' * (X*Z - Y)

        // Projected gradient step
        W_new = tssynth_project(Z - gradient/L, adding)

        // Update acceleration parameter
        t_new = (1 + sqrt(1 + 4*t^2))/2
        beta = (t - 1)/t_new

        Z = W_new + beta*(W_new - W)

        // Check convergence using projected gradient mapping
        gradient = 2 * X' * (X*W_new - Y)
        W_check = tssynth_project(W_new - gradient/L, adding)

        change = max(abs(W_check - W_new))

        W = W_new
        t = t_new

        if (change < tolerance) break
    }

    if (pgname != "") st_numscalar(pgname, change)

    if (quiet == 0 & iteration == 100000 & change >= tolerance) {
        printf("Warning: Maximum optimization iterations reached.\n")
    }

    return(W)
}

// Check uniqueness of the estimated weights (It might be wrong. I did not
//                                            completely examine it.)
real scalar tssynth_unique(
    real matrix X,
    real colvector W,
    real scalar T0,
    real scalar adding,
    real scalar intercept,
    real scalar alpha,
    real scalar tol)
{
    class LinearProgram scalar q
    real matrix X0, A0, Aeq
    real colvector target, rhs
    real rowvector c, lower, upper
    real rowvector bmin, bmax
    real scalar n_donors, n_coef, j, optval

    n_donors = cols(X)
    X0 = X[|1,1 \ T0,n_donors|]

    if (intercept == 1) {
        A0 = J(T0,1,1), X0
        target = J(T0,1,alpha) + X0*W
    }
    else {
        A0 = X0
        target = X0*W
    }

    n_coef = cols(A0)
    Aeq = A0
    rhs = target

    if (adding == 1) {
        if (intercept == 1) {
            Aeq = Aeq \ (0, J(1,n_donors,1))
        }
        else {
            Aeq = Aeq \ J(1,n_donors,1)
        }

        rhs = rhs \ 1
    }

    if (intercept == 1) {
        lower = (., J(1,n_donors,0))
    }
    else {
        lower = J(1,n_donors,0)
    }

    upper = J(1,n_coef,.)

    for (j=1; j<=n_coef; j++) {

        c = J(1,n_coef,0)
        c[j] = 1

        q = LinearProgram()
        q.setCoefficients(c)
        q.setMaxOrMin("min")
        q.setEquality(Aeq,rhs)
        q.setBounds(lower,upper)
        optval = q.optimize()

        if (q.converged()!=1) {
            if (q.errorcode()==2) {
                printf("Non-unique coefficient detected: unbounded minimum.\n")
                return(0)
            }

            errprintf("Uniqueness diagnostic failed. LP error code: %g\n",
                q.errorcode())
            _error(498)
        }

        bmin = q.parameters()

        q = LinearProgram()
        q.setCoefficients(c)
        q.setMaxOrMin("max")
        q.setEquality(Aeq,rhs)
        q.setBounds(lower,upper)
        optval = q.optimize()

        if (q.converged()!=1) {
            if (q.errorcode()==2) {
                printf("Non-unique coefficient detected: unbounded maximum.\n")
                return(0)
            }

            errprintf("Uniqueness diagnostic failed. LP error code: %g\n",
                q.errorcode())
            _error(498)
        }

        bmax = q.parameters()

        if (abs(bmax[j]-bmin[j]) > tol) {

            if (intercept == 1 & j == 1) {
                printf("Non-unique intercept detected.\n")
            }
            else {
                if (intercept == 1) {
                    printf("Non-unique donor weight detected at donor %g.\n", j-1)
                }
                else {
                    printf("Non-unique donor weight detected at donor %g.\n", j)
                }
            }

            printf("Minimum = %12.8f; Maximum = %12.8f\n",
                bmin[j],bmax[j])

            return(0)
        }
    }

    printf("All coefficients are uniquely identified.\n")
    return(1)
}

void tssynth_estimate(
    string scalar Yname,
    string scalar Xname,
    real scalar T0,
    real scalar adding,
    real scalar intercept,
    string scalar Wname,
    string scalar alphaname,
    string scalar Yhatname,
    string scalar residualname,
    string scalar RMSPEname,
    string scalar pgname,
    string scalar uniquename)
{
    real matrix X, X_pre
    real colvector Y, Y_pre, W
    real colvector Y_hat, difference
    real rowvector Xmean
    real scalar alpha, Ymean, RMSPE, unique

    Y = st_matrix(Yname)
    X = st_matrix(Xname)

    // Extract pre-treatment observations
    Y_pre = Y[|1,1 \ T0,1|]
    X_pre = X[|1,1 \ T0,cols(X)|]

    alpha = 0

    // Remove pre-treatment means if intercept is required
    if (intercept == 1) {

        Ymean = mean(Y_pre)
        Xmean = mean(X_pre)

        Y_pre = Y_pre :- Ymean
        X_pre = X_pre :- J(rows(X_pre),1,1)*Xmean
    }

    // Estimate donor weights
    W = tssynth_optimize(X_pre, Y_pre, adding, pgname, 0)

    // Recover intercept
    if (intercept == 1) {
        alpha = Ymean - Xmean*W
    }

    // Calculate synthetic outcome for all periods
    Y_hat = J(rows(X),1,1)*alpha + X*W

    // Calculate difference
    difference = Y - Y_hat

    // Calculate pre-treatment RMSPE
    RMSPE = sqrt(mean(difference[|1,1 \ T0,1|]:^2))

    // Check whether donor weights are uniquely identified
    unique = tssynth_unique(X, W, T0, adding, intercept, alpha, 1e-7)

    st_matrix(Wname, W)
    st_numscalar(alphaname, alpha)
    st_matrix(Yhatname, Y_hat)
    st_matrix(residualname, difference)
    st_numscalar(RMSPEname, RMSPE)
    st_numscalar(uniquename, unique)
}

// Calculate period-specific in-space placebo p-values

void tssynth_placebo_p(
    string scalar Yallname,
    real scalar T0,
    real scalar adding,
    real scalar intercept,
    string scalar residualname,
    string scalar RMSPEname,
    real scalar onesided,
    real scalar standardize,
    string scalar labelsname,
    string scalar Pname,
    string scalar Pavgname,
	string scalar Sname)
{
    real matrix Yall, X, X_pre, S
    real colvector Y, Y_pre, W, Y_hat, difference
    real colvector actual_residuals, actual_std
    real rowvector Xmean, index
    real matrix P
    real rowvector avgS
    real scalar N, T, j, i
    real scalar alpha, Ymean, RMSPE, actual_RMSPE
    real scalar count
    real scalar T1, avg_actual, avg_count, avg_p

    // Load the complete outcome matrix:
    // first column = actual treated unit
    // remaining columns = control units
    Yall = st_matrix(Yallname)

    T = rows(Yall)
    N = cols(Yall)

    actual_residuals = st_matrix(residualname)
    actual_RMSPE = st_numscalar(RMSPEname)

    if (standardize == 1) {

        if (actual_RMSPE == 0 | missing(actual_RMSPE)) {
            errprintf("Standardized placebo inference requires positive treated-unit pre-treatment RMSPE.\n")
            _error(498)
        }

        actual_std = actual_residuals / actual_RMSPE
    }
    else {
        actual_std = actual_residuals
    }

    // Store placebo difference for all placebo units
    S = J(T, N-1, .)

    // Estimate each placebo model
    printf("Running placebos: ")

    for (j=2; j<=N; j++) {

        printf("%s... ", st_local(labelsname + strofreal(j-1)))
        displayflush()

        // Pseudo-treated outcome
        Y = Yall[,j]

        // All other units become donors, including
        // the actual treated unit
        index = select(1..N, (1..N):!=j)
        X = Yall[,index]

        // Extract pre-treatment observations
        Y_pre = Y[|1,1 \ T0,1|]
        X_pre = X[|1,1 \ T0,cols(X)|]

        alpha = 0

        // Remove means when an intercept is included
        if (intercept == 1) {

            Ymean = mean(Y_pre)
            Xmean = mean(X_pre)

            Y_pre = Y_pre :- Ymean
            X_pre = X_pre :- J(T0,1,1)*Xmean
        }

        // Estimate weights silently, without LP uniqueness
        W = tssynth_optimize(X_pre, Y_pre, adding, "", 1)

        // Recover intercept
        if (intercept == 1) {
            alpha = Ymean - Xmean*W
        }

        // Construct synthetic outcome
        Y_hat = J(T,1,1)*alpha + X*W

        // Calculate difference
        difference = Y - Y_hat

        // Calculate placebo pre-treatment RMSPE
        RMSPE = sqrt(mean(difference[|1,1 \ T0,1|]:^2))

        if (standardize == 1) {

            if (RMSPE == 0 | missing(RMSPE)) {
                errprintf("Standardized placebo inference encountered zero pre-treatment RMSPE.\n")
                _error(498)
            }

            S[,j-1] = difference / RMSPE
        }
        else {
            S[,j-1] = difference
        }
    }

    printf("\n")

    // Initialize p-values; pre-treatment values remain missing
    P = J(T,1,.)

    // Calculate period-specific p-values
    for (i=T0+1; i<=T; i++) {

        if (onesided == 0) {

            // Two-sided test
            count = sum(abs(S[i,.]) :>= abs(actual_std[i]))

        }
        else {

            // One-sided test:
            // negative actual effect -> left tail
            // positive actual effect -> right tail
            if (actual_std[i] < 0) {
                count = sum(S[i,.] :<= actual_std[i])
            }
            else if (actual_std[i] > 0) {
                count = sum(S[i,.] :>= actual_std[i])
            }
            else {
                // A zero actual effect has no direction
                count = N-1
            }
        }

        // Finite-sample rank p-value
        P[i] = (1 + count) / N
    }
    
    // Average standardized effects over post-treatment periods
    T1 = T-T0

    avg_actual = mean(actual_std[|T0+1,1 \ T,1|])

    avgS = J(1,N-1,.)

    for (j=1; j<=N-1; j++) {
        avgS[j] = mean(S[|T0+1,j \ T,j|])
    }

    // Calculate average-effect p-value
    if (onesided == 0) {

        // Two-sided test
        avg_count = sum(abs(avgS) :>= abs(avg_actual))

    }
    else {

        // One-sided test
        if (avg_actual < 0) {
            avg_count = sum(avgS :<= avg_actual)
        }
        else if (avg_actual > 0) {
            avg_count = sum(avgS :>= avg_actual)
        }
        else {
            avg_count = N-1
        }
    }

    // Finite-sample rank p-value
    avg_p = (1+avg_count)/N

    st_numscalar(Pavgname, avg_p)
    st_matrix(Pname, P)
	st_matrix(Sname, S)
}

// Leave-one-unit-out robustness test

void tssynth_louo(
    string scalar Yname,
    string scalar Xname,
    string scalar Wname,
    real scalar T0,
    real scalar adding,
    real scalar intercept,
    real scalar tol,
    string scalar labelsname,
	string scalar dispname,
    string scalar YhatLOOname,
    string scalar DifLOOname,
    string scalar Sumname,
    string scalar Nname,
    string scalar droppedname,
	string scalar idxname)
{
    real matrix X, X_sub, X_pre, Yhat_loo, Dif_loo, Sum_mat
    real colvector Y, Y_pre, W, W_sub, Y_hat, diff, pos_idx
    real rowvector Xmean, keep_idx
    string rowvector names, dropped_names
    real scalar T, J, K, k, j
    real scalar alpha, Ymean, rmspe, att

    Y = st_matrix(Yname)
    X = st_matrix(Xname)
    W = st_matrix(Wname)

    T = rows(Y)
    J = cols(X)

    names = tokens(st_local(labelsname))
    pos_idx = selectindex(W :> tol)
    K = length(pos_idx)

    st_numscalar(Nname, K)

    if (K == 0) {
        st_local(droppedname, "")
		st_local(idxname, "")
        return
    }

    Yhat_loo = J(T, K, .)
    Dif_loo  = J(T, K, .)
    Sum_mat  = J(K, 2, .)
    dropped_names = J(1, K, "")

    printf("Running leave-one-unit-out: ")

    for (k=1; k<=K; k++) {

        j = pos_idx[k]
        dropped_names[k] = names[j]

        printf("%s... ", st_local(dispname + strofreal(j)))
        displayflush()

        keep_idx = select(1..J, (1..J):!=j)
        X_sub = X[, keep_idx]

        Y_pre = Y[|1,1 \ T0,1|]
        X_pre = X_sub[|1,1 \ T0,cols(X_sub)|]

        alpha = 0

        if (intercept == 1) {
            Ymean = mean(Y_pre)
            Xmean = mean(X_pre)

            Y_pre = Y_pre :- Ymean
            X_pre = X_pre :- J(T0,1,1)*Xmean
        }

        W_sub = tssynth_optimize(X_pre, Y_pre, adding, "", 1)

        if (intercept == 1) {
            alpha = Ymean - Xmean*W_sub
        }

        Y_hat = J(T,1,1)*alpha + X_sub*W_sub
        diff  = Y - Y_hat

        rmspe = sqrt(mean(diff[|1,1 \ T0,1|]:^2))

        if (T > T0) {
            att = mean(diff[|T0+1,1 \ T,1|])
        }
        else {
            att = .
        }

        Yhat_loo[, k] = Y_hat
        Dif_loo[, k]  = diff
        Sum_mat[k, .] = (att, rmspe)
    }

    printf("\n")

    st_matrix(YhatLOOname, Yhat_loo)
    st_matrix(DifLOOname, Dif_loo)
    st_matrix(Sumname, Sum_mat)
    st_local(droppedname, invtokens(dropped_names))
	st_local(idxname, invtokens(strofreal(pos_idx')))
	
}

//******************************************************************************
//                    Mata functions: Restriction tests
//******************************************************************************

real colvector tssc_fit_silent(
    real matrix X,
    real colvector Y)
{
    real colvector W, Wnew, Z, gradient, Wcheck
    real scalar L, t, tnew, beta
    real scalar iteration, tolerance, change

    W = J(cols(X),1,1/cols(X))
    Z = W
    t = 1

    L = 2*sum(X:^2)

    if (L <= 0 | missing(L)) {
        errprintf("Invalid subsample optimization problem.\n")
        _error(498)
    }

    tolerance = 1e-8

    for (iteration=1; iteration<=500000; iteration++) {

        gradient = 2*X'*(X*Z-Y)

        Wnew = rowmax((Z-gradient/L, J(cols(X),1,0)))

        tnew = (1+sqrt(1+4*t^2))/2
        beta = (t-1)/tnew

        Z = Wnew+beta*(Wnew-W)

        gradient = 2*X'*(X*Wnew-Y)

        Wcheck = rowmax((Wnew-gradient/L, J(cols(X),1,0)))

        change = max(abs(Wcheck-Wnew))

        W = Wnew
        t = tnew

        if (change<tolerance) {
            return(W)
        }
    }

    errprintf("Warning: Subsample optimization did not converge.\n")
    _error(498)

    return(W)
}

// Main TSSC subsampling procedure

void tssc_subsample(
    string scalar Yname,
    string scalar Xname,
    real scalar T0,
    real scalar m,
    real scalar B,
    real scalar alpha0,
    real scalar sumw0,
    real scalar level,
    string scalar SIMname,
    string scalar CRITname,
    string scalar Vname)
{
    real colvector Y, Ystar, index, W
    real colvector delta, d
    real matrix X, Xstar, D, V, Vinv
    real matrix SIM, CRIT
    real rowvector Xmean
    real colvector joint_sorted, add_sorted, int_sorted
    real scalar Ymean, alpha, sumw
    real scalar b, gamma
    real scalar joint_obs, add_obs, int_obs
    real scalar joint_low, joint_high
    real scalar add_low, add_high
    real scalar int_low, int_high
    real scalar ilo, ihi
    real scalar joint_rej, add_rej, int_rej

    // Load full-sample pre-treatment data
    Y = st_matrix(Yname)
    X = st_matrix(Xname)

    Y = Y[|1,1 \ T0,1|]
    X = X[|1,1 \ T0,cols(X)|]

    // Full-sample restriction deviations
    d = (sumw0-1 \ alpha0)

    // Initialize matrices
    SIM = J(B,3,.)
    D = J(B,2,.)

    // Subsampling with replacement

    for (b=1; b<=B; b++) {

        index = floor(runiform(m,1):*T0):+1

        Ystar = Y[index,.]
        Xstar = X[index,.]

        // Estimate MSC(c) on subsample
        Ymean = mean(Ystar)
        Xmean = mean(Xstar)

        W = tssc_fit_silent( ///
            Xstar :- J(m,1,1)*Xmean, ///
            Ystar :- Ymean)

        // Recover intercept
        alpha = Ymean-Xmean*W

        // Sum of donor weights
        sumw = sum(W)

        // Difference from full-sample estimates
        delta = (sumw-sumw0 \ alpha-alpha0)

        D[b,.] = delta'
    }

    // Covariance estimator
    // V = (m/B) * sum(delta_b * delta_b')

    V = (m/B)*(D'*D)

    // Require nonsingular covariance matrix
    if (rank(V)<2) {
        errprintf("The joint-test covariance matrix is singular.\n")
        errprintf("Try a different subsample size or more replications.\n")
        _error(498)
    }

    Vinv = invsym(V)

    // Observed test statistics
    joint_obs = T0*(d'*Vinv*d)
    add_obs = T0*d[1]^2
    int_obs = T0*d[2]^2

    // Subsample test statistics
    for (b=1; b<=B; b++) {

        delta = D[b,.]'

        SIM[b,1] = m*(delta'*Vinv*delta)
        SIM[b,2] = m*delta[1]^2
        SIM[b,3] = m*delta[2]^2
    }

    // Empirical critical intervals
    gamma = 1-level/100

    ilo = max((1,floor(gamma*B/2)))
    ihi = min((B,ceil((1-gamma/2)*B)))

    joint_sorted = sort(SIM[,1],1)
    add_sorted = sort(SIM[,2],1)
    int_sorted = sort(SIM[,3],1)

    joint_low = joint_sorted[ilo]
    joint_high = joint_sorted[ihi]

    add_low = add_sorted[ilo]
    add_high = add_sorted[ihi]

    int_low = int_sorted[ilo]
    int_high = int_sorted[ihi]

    // Test decisions
    // 1 = reject; 0 = do not reject

    joint_rej = (joint_obs<joint_low | joint_obs>joint_high)
    add_rej = (add_obs<add_low | add_obs>add_high)
    int_rej = (int_obs<int_low | int_obs>int_high)

    CRIT = (
        joint_obs, joint_low, joint_high, joint_rej \
        add_obs, add_low, add_high, add_rej \
        int_obs, int_low, int_high, int_rej
    )

    st_matrix(SIMname,SIM)
    st_matrix(CRITname,CRIT)
    st_matrix(Vname,V)
}

end
