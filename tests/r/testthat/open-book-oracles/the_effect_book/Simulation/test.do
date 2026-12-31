* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Extracted from https://theeffectbook.net/ch-Simulation.html
* --- Stata block 1 ---
* Usually we want a blank slate
clear
* How many observations do we want? Here, 200
set obs 200

* If we want the random data to be the same every time, set a seed
set seed 1000

* Normal data is by default mean 0, sd 1
g eps = rnormal()
* Uniform data is by default from 0 to 1
g Y = runiform()
* For unequal probabilities with binary data,
* use rbinomial
g X = rbinomial(1, .2)

* --- Stata block 2 ---
* Usually we want a blank slate
clear
* How many observations do we want? Here, 200
set obs 200

* If we want the random data to be the same every time, set a seed
set seed 1000

* W only varies from 0 to .1
g W = runiform(0, .1)
g X = runiform() < .2 + W
* The true effect of X on Y is 3
g Y = 3*X + W + rnormal()

* --- Stata block 3 ---
* Make sure the seed goes OUTSIDE the function. It makes the random data
* the same every time, but we want DIFFERENT results each time we run it
* (but the same set of different results, thus the seed)
set seed 1000

* Create a function with program define. It will throw an error if there's 
* already a function with that name, so we must drop it first if it's there
* But ugh... dropping will error if it's NOT there. So we capture the drop
* to ignore any error in dropping
capture program drop create_data
program define create_data
    * `1': first thing typed after the command name, which can be our N
    local N = `1'
    
    clear
    set obs `N'
    
    g W = runiform(0, .1)
    g X = runiform() < .2 + W
    * The true effect of X on Y is 3
    g Y = 3*X + W + rnormal()
    * End ends the program
    * Unlike the other languages we aren't returning anything,
    * instead the data we've created here is just... our data now.
end

* Run our function!
create_data 500

* --- Stata block 4 ---
* The first() egen function is in egenmore; ssc install egenmore if necessary
set seed 1000

capture program drop create_panel_data
program define create_panel_data
    * `1': the first thing typed after the command name, which can be N
    local N = `1'
    * The second thing can be our T
    local T = `2'
    
    clear
    * We want N*T observations
    local obs = `N'*`T'
    set obs `obs'
    
    * Create individual IDs by repeating 1 T times, then 2 T times, etc.
    * We can do this with floor((_n-1)/`T') since _n is the row number
    * Think about why this works!
    g ID = floor((_n-1)/`T')
    * Now we want time IDs by repeating 1, 2, 3, ..., T a full N times.
    * We can do this with mod(_n,`T'), which gives the remainder from
    * _n/`T'. Think about why this works!
    g t = mod((_n-1),`T')
    
    * Individual and time-varying data
    g W1 = rnormal()
    
    * This variable will be constant at the individual level.
    * We start by making a variable just like W1
    g temp = rnormal()
    * But then use egen to apply it to all observations with the same ID
    by ID, sort: egen W2 = first(temp)
    drop temp
    
    * Create X based on W1 and W2
    g X = 2*W1 + 1.5*W2 + rnormal()
    * The true effect of X on Y is 3 but W1 and W2 cause Y too
    g Y = 3*X + W1 - 2*W2 + rnormal()
end

create_panel_data 100 5

* --- Stata block 5 ---
set seed 1000

capture program drop create_het_data
program define create_het_data
    * `1`: the first thing typed after the command name, which can be N
    local N = `1'
    clear
    set obs `N'
    
    g X = runiform()
    
    * Let the standard deviation of the error
    * Be related to X. Heteroskedasticity!
    g Y = 3*X + rnormal(0, 5*X)
end

create_het_data 500

* --- Stata block 6 ---
* The first() egen function is in egenmore; ssc install egenmore if necessary
set seed 1000

capture program drop create_clus_data
program define create_clus_data
    * `1': the first thing typed after the command name, which can be N
    local N = `1'
    * The second thing can be our T
    local T = `2'
    
    clear
    * We want N*T observations
    local obs = `N'*`T'
    set obs `obs'
    
    * We'll be making errors clustered by ID
    * so we can follow the same steps from when we made panel data
    g ID = floor((_n-1)/`T')
    g t = mod((_n-1),`T')
    
    * Individual and time-varying data
    g W = rnormal()
    
    * An error component at the individual level
    g temp = rnormal()
    * Use egen to apply the value to all observations with the same ID
    by ID, sort: egen C = first(temp)
    drop temp
    
    * Create X 
    g X = 2*W + rnormal()
    * The error term has two components: the individual cluster C, 
    * and the individual-and-time-varying element
    g Y = 3*X + (C + rnormal())
end

create_clus_data 100 5

* --- Stata block 7 ---
set seed 1000

capture program drop est_model
program define est_model
    * `1: the first thing typed after the command name, which can be N
    local N = `1'
    * The second thing can be our T
    local T = `2'
    
    * Create our data. This uses create_clus_data from earlier
    create_clus_data `N' `T'
    
    * Run a model that should be unbiased
    * if clustered errors themselves don't bias us!
    reg Y X W   
end

* Run our model
est_model 200 5
* and get the estimate
display _b[X]

* --- Stata block 8 ---
set seed 1000

* Use forvalues to loop from 1 to 1000 to estimate 1000 times
forvalues i = 1(1)1000 {
    * We don't need to see the whole regression, so use quietly
    quietly est_model 200 5
    
    * But let's print out the result!
    display _b[X]
}

* --- Stata block 9 ---
set seed 1000

* Our "parent" data set will store our results
clear
* We're going to run 1000 times and so need 1000
* observations to store data in
set obs 1000
* and a variable to store them in
g estimates = .

* Estimate the model 1000 times
forvalues i = 1(1)1000 {
    * preserve to store our parent data
    preserve
    quietly est_model 200 5
    * restore to get parent data back
    restore
    * and save the result in the ith row of data
    replace estimates = _b[X] in `i'
}

* --- Stata block 10 ---
set seed 1000

* Data creation function
capture program drop create_data
program define create_data
    clear
    local N = `1'
    * The second argument will let us be a bit more flexible - 
    * we can pick our own true effect!
    local true = `2'
    
    set obs `N'
    
    g X = rnormal()
    g Y = `true'*X + rnormal()
end

* Model estimation function
capture program drop est_model
program define est_model
    local N = `1'
    * Our second argument will be  the proportion to keep in 
    * each tail so .2 would mean keep the bottom 20% and top 20%
    local keep = `2'
    local true = `3'    
    
    create_data `N' `true'
    
    * Since X has no missings, if we sort by X, the top and bottom X% 
    * of X will be in the first and last X% of observations
    * Agus' estimator!
    sort X
    drop if _n > `keep'*`N' & _n < (1-`keep')*`N'
    reg Y X
end

* To return multiple things, we need only to have
* Multiple "parent" variables to store them in
clear
set obs 1000
g estimate = .
g se = .

forvalues i = 1(1)1000 {
    preserve
    quietly est_model 1000 .2 2
    restore
    
    replace estimate = _b[X] in `i'
    replace se = _se[X] in `i'
}

summ estimate se

* --- Stata block 11 ---
set seed 1000

* Stata can make horse races a bit tricky since 
* _b and _se only report the *most recent* regression results
* But we can store and restore our estimates to get around this!

* Model estimation function
capture program drop est_model
program define est_model
    local N = `1'
    local keep = `2'
    local true = `3'    
    
    create_data `N' `true'
    
    * Regular estimator!
    reg Y X
    estimates store regular
    
    * Agus' estimator!
    sort X
    drop if _n > `keep'*`N' & _n < (1-`keep')*`N'
    reg Y X
    estimates store agus
end

* Now for the parent data and our loop
clear
set obs 1000
g estimate_agus = .
g estimate_reg = .

forvalues i = 1(1)1000 {
    preserve
    quietly est_model 1000 .2 2
    restore
    
    * Bring back the Agus model
    estimates restore agus
    replace estimate_agus = _b[X] in `i'
    
    * And now the regular one
    estimates restore regular
    replace estimate_reg = _b[X] in `i'
}

* Summarize our results
summ estimate_agus estimate_reg

* --- Stata block 12 ---
set seed 1000

* Have settings for strength of W -> X and for W -> Y
* These are relative to the standard deviation
* of the random components of X and Y, which are 1 each
* (rnormal() defaults to a standard deviation of 1)
capture program drop create_data
program define create_data
    * Our first, second, and third arguments
    * are sample size, W -> X, and W -> Y
    local N = `1'
    local effectWX = `2'
    local effectWY = `3'
    
    clear
    set obs `N'
    g W = rnormal()
    g X = `effectWX'*W + rnormal()
    * True effect is 5
    g Y = 5*X + `effectWY'*W + rnormal()
end
    
* Our estimation function
capture program drop est_model
program define est_model
    local N = `1'
    local effectWX = `2'
    local effectWY = `3'
    
    create_data `1' `2' `3'
    
    * Biased estimator-no W control! But how bad is it?
    reg Y X
end

* Iteration function! Option iters determined number of iterations
capture program drop iterate
program define iterate
    local N = `1'
    local effectWX = `2'
    local effectWY = `3'
    local iter = `4'
    
    * We don't need all this output! Use quietly{}
    quietly {
        clear
        set obs `iter'
        g estimate = .
        
        forvalues i = 1(1)`iter' {
            * Let's keep track of how far along we are
            * Print every 100th iteration
            if (mod(`i',100) == 0) {
                * Noisily to counteract the quietly{}
                noisily display `i'
            }
            
            preserve
            est_model `N' `effectWX' `effectWY'
            restore
            replace estimate = _b[X] in `i'
        }
        
        * We want to know *how biased* it is, so compare to true-effect 5
        replace estimate = estimate - 5
    }
    
    summ estimate
end

* Now try different settings to see how bias changes!
* Here we'll use a small number of iterations (200) to 
* speed things up, but in general bigger is better

* Should be unbiased
iterate 2000 0 0 200
* Should still be unbiased
iterate 2000 0 1 200
* How much bias? 
iterate 2000 1 1 200
* Now?
iterate 2000 .1 .1 200
* Does it make a difference whether the effect
* is stronger on X or Y?
iterate 2000 .5 .1 200
iterate 2000 .1 .5 200

* --- Stata block 13 ---
set seed 1000

* Follow the description in the text for data creation. Since we want to 
* get minimum sample size and minimum detectable effect, allow both
* sample size and effect to vary.
* diff is the difference in effects between boys and girls
capture program drop create_data
program define create_data
    local N = `1'
    local effect = `2'
    local diff = `3'
    
    clear
    set obs `N'
    
    g W = rnormal()
    g girl = runiformint(0,1)
    * A one-SD change in W makes treatment 10% less likely
    g Training = runiform() + .1*W < .5
    g Test = `effect'*Training + `diff'*girl*Training + ///
  4*W + rnormal(0,9)
end

* Our estimation function
capture program drop est_model
program define est_model
    local N = `1'
    local effect = `2'
    local diff = `3'
    
    create_data `N' `effect' `diff'
    
    * Out model
    reg Test i.girl##i.Training W
end

* Iteration function!
capture program drop iterate
program define iterate
    local N = `1'
    local effect = `2'
    local diff = `3'
    local iters = `4'
    
    quietly {
        * Parent data
        clear
        set obs `iters'
        g significant = .
        
        forvalues i = 1(1)`iters' {
            * Keep track of progress
            if (mod(`i',100) == 0) {
                display `i'
            }
            
            preserve
            est_model `N' `effect' `diff'
            restore
            
            * Get significance of the interaction (1.girl#1.Training)
            matrix R = r(table)
            matrix p = R["pvalue","1.girl#1.Training"]
            local sig = p[1,1] < .05
            replace significant = `sig' in `i'
        }
        
        * Get proportion significant
        summ significant
    }
    display r(mean)
end

* Let's find the minimum sample size
* Look for the first N with power above 90%
foreach N in 10000 15000 20000 25000 {
    display "Sample size `N'. Power:"
    iterate `N' 2 .8 500
}

* Now for the minimum detectable effect
* Look for the first effect with power above 90%
foreach diff in .8 1.6 2.4 3.2 {
    display "Effect difference `diff'. Power:"
    iterate 2000 2 `diff' 500
}

* --- Stata block 14 ---
set seed 1000
* Get data
sysuse auto.dta, clear

* Estimation model
capture program drop est_model
program def est_model
    quietly: reg price mpg weight
end

* The bootstrap command is only a slight difference from the simulate and 
* bstat approach in the Matching chapter. Just expanding the toolkit!
bootstrap, reps(1000): est_model
