
* Example 1: Implementing the Restriction Tests of Li and Shankar (2024)

use "https://raw.githubusercontent.com/firouzima/tssynth/master/data/mock_data.dta", clear

xtset unit time

tssynth outcome, trunit(0) trperiod(77) tssc_seed(1304) graph

local mygraphs predgraph gapgraph

graph combine `mygraphs', cols(1) altshrink
graph export mock_graph.png, width(1600) height(1000) replace

* Example 2: Estimating Treatment Effects Using Alternative Synthetic Control Variants

local methods sc msca mscb mscc

foreach m of local methods {
    qui tssynth outcome, trunit(0) trperiod(77) method(`m')
    di as text "`m': " as result %12.5f e(ATT)
}

* Example 3: German reunification provided by Francis (2025)

use "https://raw.githubusercontent.com/firouzima/tssynth/master/data/repgermany_wdi2002.dta", clear

xtset country_id year

tssynth gdp, trunit(17) trperiod(1990) tssc_reps(1000) tssc_seed(1304) ///
             vce(placebo stand) louo graph

local mygraphs predgraph louograph gapgraph placebograph

graph combine `mygraphs', cols(2) altshrink
graph export germany_graph.png, width(1600) height(1000) replace
