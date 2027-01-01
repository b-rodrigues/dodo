* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Eleanor Murray Stata code, chapter17_2024.do, PROGRAM 17.5

Estimating of median survival time ratio via a structural nested AFT model
Data from NHEFS
Section 17.6

Code for Program 17.5 written in collaboration with (and largely by):
Drs Miguel-Angel Luque, Camille Maringe, & Matthew Smith, 
London School of Hygiene & Tropical Medicine;
Aramayis Dallakyan, 
StataCorp LLC
July 2024
***************************************************************/

clear all
use "nhefs.dta"

/*Some preprocessing of the data*/
gen survtime = .
replace survtime = (yrdth - 83)*12 + modth if death ==1
* yrdth ranges from 83 to 92*

/*Model to estimate E[A|L]*/
quietly logistic qsmk sex race c.age##c.age i.education c.smokeintensity##c.smokeintensity c.smokeyrs##c.smokeyrs i.exercise i.active c.wt71##c.wt71
predict p_qsmk, pr

/*Create a counter of events*/
sort seqn
drop if survtime > 120 | survtime ==.
gen events_used = .
replace events_used =_n - 1 

egen Amax = max(qsmk)
egen Amin = min(qsmk)
mkmat qsmk p_qsmk Amax Amin survtime, matrix(unomat)

	
mata:
void sumeef(todo, psi, unomat, estimeq, g, H)
{
	real matrix Smat
	real scalar qsmk
	real scalar T
	real scalar T_thresh
	real scalar EA
	real matrix Sval
	real matrix Save
	real matrix sigma
	
	r = rows(unomat)
	Smat = J(r, 1, 0)

	d = 0
	qsmk = .
	T = .
	T_thresh = .
	EA = .
	for (i = 1 ; i<=r; i++){
		qsmk = unomat[i,1]
		T = unomat[i,5]
		if (psi >=0 ) {
			T_thresh = log(120/T)
			if (qsmk==0){
				d = 1
			}
			else {
				if (qsmk==1 & psi <= T_thresh) {
					d = 1
				}
			}
		}
		else {
			T_thresh = log(T/120)
			if (qsmk==1)	{
				d = 1
			}
			else {
				if (qsmk==0 & psi > T_thresh) {
					d = 1
				}
				else d = 0
			}
		}
	
		EA = unomat[i,2]
		Smat[i,1] = d*(qsmk-EA)
	}
	
	Sval = colsum(Smat[,1])
	Save = Sval/r
	for (i = 1; i<=r; i++){
		Smat[i] = Smat[i] - Save
	}

	sigma = (Smat')*(Smat)
	if (sigma == 0) {
		sigma = 1.0e-16
	}
	else sigma = sigma

	estimeq = (Sval) * luinv(sigma) * (Sval')
}
end

/*Nelder-Mead Simplex optimization: note, this optimization does not converge.
mata:
unomat = st_matrix("unomat")
S=optimize_init()
optimize_init_which(S, "min")
optimize_init_evaluator(S,&sumeef())
optimize_init_params(S,0)
optimize_init_evaluatortype(S,"d0")
optimize_init_argument(S, 1, unomat)
optimize_init_technique(S,"nm")
optimize_init_nmsimplexdeltas(S,J(1,1,1e-9))
optimize_init_conv_ptol(S, 1e-10)
optimize_init_valueid(S,"psi")

optimize(S)
optimize_result_converged(S)

optimize_result_params(S)
optimize_result_value(S)

end
*/

/*Alternative Optimization scheme: 
Davidon-Fletcher-Powell for 2 iterations; 
modified Newton-Raphson for 25 iterations*/
mata:
unomat = st_matrix("unomat")
S=optimize_init()
optimize_init_which(S, "min")
optimize_init_technique(S, "dfp 2 nr 25")
optimize_init_argument(S, 1, unomat)
optimize_init_evaluator(S,&sumeef())
optimize_init_params(S,0)
optimize_init_argument(S, 1, unomat)
optimize_init_evaluatortype(S,"d0")

optimize(S)
optimize_result_converged(S)

optimize_result_params(S)
optimize_result_value(S)

psi1 = optimize_result_params(S)
objfunc = (optimize_result_value(S))


/*Confidence intervals: simple bisection*/
real scalar sumeef_est( real scalar psi, real matrix unomat)
{

	real matrix Smat
	real scalar qsmk
	real scalar T
	real scalar T_thresh
	real scalar EA
	real matrix Sval
	real matrix Save
	real matrix sigma
	
	r = rows(unomat)
	Smat = J(r, 1, 0)

	d = 0
	qsmk = .
	T = .
	T_thresh = .
	EA = .
	for (i = 1 ; i<=r; i++){
		qsmk = unomat[i,1]
		T = unomat[i,5]
		T_thresh = log(120/T)
		if (psi >=0 ) {
			if ((qsmk==0) || (qsmk==1 && psi <= T_thresh)){
				d = 1
			}
			else {
				d = 0
			}
		}
		else {
			if (qsmk== 1 || (qsmk==0 && psi > -T_thresh)){
				d = 1
			}
			else {
				d = 0
			}			
		}
		
		EA = unomat[i,2]
		Smat[i,1] = d*(qsmk-EA)
	}
	Sval = colsum(Smat[,1])
	Save = Sval/r
	for (i = 1; i<=r; i++){
		Smat[i] = Smat[i] - Save
	}

	sigma = (Smat')*(Smat)
	if (sigma == 0) {
		sigma = 1.0e-16
	}
	else sigma = sigma

	estimeq = (Sval) * luinv(sigma) * (Sval')

	return(estimeq)
}

real scalar for_conf(real scalar x, real matrix unomat)
{
	return(sumeef_est(x, unomat) - 3.84)
}

/*Confidence intervals: improved bisection*/
real colvector bisect(real scalar objfunc, real scalar psi1,
	real matrix unomat)
{
	chi_sq = 3.84
	increm = 0.1
	if (objfunc < chi_sq) {
		psilow = psi1
		testlow = objfunc
		countlow = 0
		while( testlow < chi_sq & countlow < 100) {
			psilow = psilow-increm
			testlow = sumeef_est(psilow, unomat)
			countlow = countlow + 1			
		}
		psihigh = psi1
		testhigh = objfunc
		counthigh = 0
		while (testhigh < chi_sq & counthigh < 100){
			psihigh = psihigh + increm
			testhigh = sumeef_est(psihigh,unomat)
			counthigh = counthigh + 1
		}
		if ((testhigh > chi_sq) & (testlow > chi_sq)){
			left = psi1
			fleft = objfunc-chi_sq
			right = psihigh
			fright = testhigh-chi_sq
			middle = (left  + right) / 2
			fmiddle = for_conf(middle, unomat)
			count = 0
			diff = right-left
		while (!(abs(fmiddle) < 0.0001 | diff < 0.0001 | count > 100)){
			test = fmiddle * fleft
			if (test < 0){
				right = middle
				fright = fmiddle
			} else {
				left = middle
				fleft = fmiddle
			}
			middle = (left + right) / 2
			fmiddle = for_conf(middle, unomat)
			count = count + 1
			diff = right-left
		}
		psi_high = middle
		objfunc_high = fmiddle + chi_sq
	    
		left = psilow
		fleft = testlow-chi_sq
		right = psi1
		fright = objfunc-chi_sq
		middle = (left + right) / 2
		fmiddle = for_conf(middle, unomat)
		count = 0
		diff = right-left
		
		while(!(abs(fmiddle) < 0.0001 | diff < 0.0001 | count > 100)){
			test = fmiddle * fleft
			if (test < 0){
				right = middle
				fright = fmiddle
			} else {
				left = middle
				fleft = fmiddle
			}
			middle = (left + right) / 2
			fmiddle = for_conf(middle, unomat)
			diff = right-left
			count = count + 1
		}
		psi_low = middle
		objfunc_low = fmiddle + chi_sq
		}
	}
	
	result = J(3, 1, 0)
	result[1,1] = psi1
	result[2,1] = psi_low
	result[3,1] = psi_high
	
	return(result)
}

bisect(objfunc, psi1, unomat)


end

