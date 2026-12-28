
* Example 1: Mock data provided by Li and Shankar (2024)

use "https://raw.githubusercontent.com/firouzima/tssynth/master/data/mock_data.dta", clear

xtset unit time

tssynth outcome, trunit(0) trperiod(77) graph

local mygraphs predgraph gapgraph

graph combine `mygraphs', cols(1) altshrink
graph export mock_graph.png, width(1600) height(1000) replace

* Example 2: German reunification provided by Francis (2025)

use "https://raw.githubusercontent.com/firouzima/tssynth/master/data/repgermany_wdi2002.dta", clear

xtset country_id year

tssynth gdp, trunit(17) trperiod(1990) vce(placebo stand) tssc_reps(1000) ///
             louo graph

local mygraphs predgraph louograph gapgraph placebograph

graph combine `mygraphs', cols(2) altshrink
graph export germany_graph.png, width(1600) height(1000) replace
