* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Extracted from https://theeffectbook.net/ch-EventStudies.html
* --- Stata block 1 ---
use google_stock.dta, clear

* Get average return in estimation window and calculate AR
summ google_return if date <= date("2015-07-31","YMD")
g AR_mean = google_return-r(mean)

* Get difference between Google and the market
g AR_market = google_return-sp500_return

* Estimate a model predicting stock price with market return
reg google_return sp500_return if date <= date("2015-07-31","YMD")
* Get the market prediction for AR_risk
predict risk_predict
g AR_risk = google_return-risk_predict

* Graph the results in the observation window
g obs = date >= date("2015-08-06", "YMD") & date <= date("2015-08-24", "YMD")

* Format the date nicely for graphing
format date %td

* Use the tsline function for time series plots
tsset date
tsline AR_risk if obs, tline(10aug2015)

* --- Stata block 2 ---
* Ten groups with ten time periods each
clear
set seed 10
set obs 100
g group = floor((_n-1)/10)
g t = mod((_n-1),10)+1

* Add an event in period 6 with a one-period effect
g Y = rnormal() + 1*(t == 6)

* ib#. lets us specify which # should be the reference
* We want 5 to be the reference, right before the event
* And exclude the regular constant (nocons)
reg Y ib5.t, vce(cluster group) nocons

* Plot the coefficients
* [reduced: coefplot] coefplot, ///
    drop(_cons) /// except the intercept
    base /// include the 5 reference
    vertical /// rotate, then plot as connected line:
    recast(line)
