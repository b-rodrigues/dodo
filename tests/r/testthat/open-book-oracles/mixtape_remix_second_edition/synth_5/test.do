* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Inference 2: Calculate the post/pre RMSPE ratio for each state
local statelist 1 2 4 5 6 8 9 10 11 12 13 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42 44 45 46 47 48 49 50 51 53 54 55 56
foreach i of local statelist {
    use ../data/synth/synth_gap_bmprate`i', clear
    generate double gap_sq = gap`i'^2
    egen double pre_mspe = mean(cond(year <= 1992, gap_sq, .))
    egen double post_mspe = mean(cond(year > 1992, gap_sq, .))
    generate double rmspe_pre = sqrt(pre_mspe)
    generate double rmspe_post = sqrt(post_mspe)
    generate double ratio = rmspe_post / rmspe_pre
    mkmat rmspe_pre rmspe_post ratio if year == 1993, matrix(state`i')
}
