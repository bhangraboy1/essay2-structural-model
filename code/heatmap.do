global root    "/Users/ashbelur/Documents/ash belur/BIGPROJECTS/phd/projects/"
global project "essay2 - structural model/"
global output  "output/"

global outputdir "${root}${project}${output}"

clear
set more off

****************************************************
* PARAMETERS
****************************************************
local beta_f 1.4
local beta_m 1.8
local alpha_f 1
local alpha_m 1
local wf 70
local wm 100
local T 16
local G 0


****************************************************
* BUILD HOURS GRID
****************************************************
local step 0.25
local maxH 16
local n = (`maxH' / `step') + 1
tempfile grid

clear
set obs `n'
gen hours_f = (`step') * (_n-1)
tempfile fgrid
save `fgrid'

clear
set obs `n'
gen hours_m = (`step') * (_n-1)
tempfile mgrid
save `mgrid'

* Cartesian product
use `fgrid', clear
cross using `mgrid'

****************************************************
* LEISURE
****************************************************
gen Lf = `T' - hours_f
gen Lm = `T' - hours_m

****************************************************
* HOUSEHOLD INCOME
****************************************************
gen Y = (`wf' + `wm')*`T' - `wf'*Lf - `wm'*Lm + `G'

****************************************************
* SHARING RULE
****************************************************
scalar sf = `wf'/(`wf' + `wm')

gen Cf = sf * Y
gen Cm = (1 - sf) * Y

****************************************************
* UTILITIES (avoid log of zero)
****************************************************
gen Uf = .
replace Uf = `alpha_f'*ln(Cf) + `beta_f'*ln(Lf) ///
    if Cf>0 & Lf>0

gen Um = .
replace Um = `alpha_m'*ln(Cm) + `beta_m'*ln(Lm) ///
    if Cm>0 & Lm>0

gen W = Uf + Um

****************************************************
* SOCIAL PLANNER OPTIMUM
****************************************************
preserve
keep if W < .
gsort -W
gen rank = _n

scalar hF_sp = hours_f[1]
scalar hM_sp = hours_m[1]
scalar W_sp  = W[1]

restore

****************************************************
* AUTARKY OPTIMA
****************************************************
scalar hF_aut = `T' - ((`beta_f' / `alpha_f') / `wf') * (((`wf' + `wm') * `T' + `G') / (1 + (`beta_f' / `alpha_f') + (`beta_m' / `alpha_m')))
scalar hM_aut = `T' - ((`beta_m' / `alpha_m') / `wm') * (((`wf' + `wm') * `T' + `G') / (1 + (`beta_f' / `alpha_f') + (`beta_m' / `alpha_m')))
display "First Term" ((`beta_f' / `alpha_f') / `wf')
display "Numerator" ((`wf' + `wm') * `T' + `G')
display "Denominator" (1 + (`beta_f' / `alpha_f') + (`beta_m' + `alpha_m'))

display "Autarky" hF_aut
display "Autarky" hM_aut

* Create Best Response Functions
bysort hours_m: egen max_Uf = max(Uf)
gen brf_f = hours_f if Uf==max_Uf

bysort hours_f: egen max_Um = max(Um)
gen brf_m = hours_m if Um == max_Um

****************************************************
* HEAT MAPS
****************************************************

* Female utility
twoway (contour Uf hours_f hours_m,	levels(20) crule(linear) scolor(blue) ecolor(red)) ///
	   (contourline Uf hours_f hours_m, levels(20) clcolor(black) clwidth(vthin)), ///
    title("Female Utility Heat Map") ///
    xtitle("Female Hours") ///
    ytitle("Male Hours") ///
	ztitle("") ///
	clegend(on) ///
	zlabel(none) ///
    name(fheat, replace)

graph export "${outputdir}/figures/female_utility_heatmap.png", replace

* Male utility
twoway (contour Um hours_f hours_m, levels(20) crule(linear) scolor(blue) ecolor(red)) ///
	   (contourline Um hours_f hours_m, levels(20) clcolor(black) clwidth(vthin)), ///
    title("Male Utility Heat Map") ///
    xtitle("Female Hours") ///
    ytitle("Male Hours") ///
	ztitle("") ///
	clegend(on) ///
	zlabel(none) ///
    name(mheat, replace)

graph export "${outputdir}/figures/male_utility_heatmap.png", replace

* Total utility
twoway ///
    (contour W hours_f hours_m, levels(100) crule(linear) scolor(blue) ecolor(red)) ///
	(contourline W hours_f hours_m, levels(100) clcolor(black) clwidth(tiny)) ///
    (scatteri `=scalar(hM_sp)'  `=scalar(hF_sp)',  msymbol(circle) mcolor(black) msize(medlarge)) ///
    (scatteri `=scalar(hM_aut)' `=scalar(hF_aut)', msymbol(circle) mcolor(blue)  msize(medlarge)) ///
	(line hours_m brf_f, lcolor(black) lwidth(thin) lpattern(line)) ///
	(line brf_m hours_f, lcolor(blue)  lwidth(thin) lpattern(line)), ///
    legend(order(1 "Social Planner" 2 "Autarky" 3 "Female BRF" 4 "Male BRF")) ///
    title("Total Household Utility Heat Map") ///
    xtitle("Female Hours") ///
	ztitle("") ///
    ytitle("Male Hours") ///
	zlabel(none) ///
    name(theat, replace)

graph export "${outputdir}/figures/total_utility_heatmap.png", replace

****************************************************
* OPTIONAL: mark planner optimum later if desired
****************************************************
