* CERTIFICATION FILE for etsauto 1.0.2
* (reference values computed with ets() of the R package forecast 9.0.2;
*  relative tolerance 1e-4)
version 16.0
clear all
set more off

* AirPassengers (monthly, 1949m1-1960m12): R selects ETS(M,Ad,M)
clear
input double y
112
118
132
129
121
135
148
148
136
119
104
118
115
126
141
135
125
149
170
170
158
133
114
140
145
150
178
163
172
178
199
199
184
162
146
166
171
180
193
181
183
218
230
242
209
191
172
194
196
196
236
235
229
243
264
272
237
211
180
201
204
188
235
227
234
264
302
293
259
229
203
229
242
233
267
269
270
315
364
347
312
274
237
278
284
277
317
313
318
374
413
405
355
306
271
306
315
301
356
348
355
422
465
467
404
347
305
336
340
318
362
348
363
435
491
505
404
359
310
337
360
342
406
396
420
472
548
559
463
407
362
405
417
391
419
461
472
535
622
606
508
461
390
432
end
gen t = tm(1949m1) + _n - 1
format t %tm
tsset t
quietly etsauto y, forecast(3) flevel(95) nomodels
assert "`e(method)'" == "ETS(M,Ad,M)"
assert reldif(e(ll),   -679.583216) < 1e-4
assert reldif(e(aicc), 1400.638432) < 1e-4
mat F = e(forecasts)
assert reldif(F[1,3], 441.801847) < 1e-4
assert reldif(F[1,4], 407.886278) < 1e-4
assert reldif(F[1,5], 475.717416) < 1e-4
assert reldif(F[3,3], 496.630047) < 1e-4
assert reldif(F[3,5], 551.688739) < 1e-4
tsappend, add(3)
predict double yhat
assert reldif(yhat[145], F[1,3]) < 1e-8
predict double e, residuals
assert !missing(e) in 1/144

* AirPassengers in logarithms, additive error and multiplicative season
* (norestrict): R gives ETS(A,N,M) with point forecasts only
drop yhat e
drop in 145/l
generate double ly = ln(y)
quietly etsauto ly, model(ANM) norestrict forecast(3) nomodels
assert "`e(method)'" == "ETS(A,N,M)"
assert reldif(e(ll),     109.252521) < 1e-4
assert reldif(e(aicc), -184.755042) < 1e-4
mat F = e(forecasts)
assert reldif(F[1,3], 6.090282) < 1e-4
assert reldif(F[2,3], 6.059669) < 1e-4
assert reldif(F[3,3], 6.211234) < 1e-4

* lynx (annual, 1821-1934): R selects ETS(M,N,N)
clear
input double y
269
321
585
871
1475
2821
3928
5943
4950
2577
523
98
184
279
409
2285
2685
3409
1824
409
151
45
68
213
546
1033
2129
2536
957
361
377
225
360
731
1638
2725
2871
2119
684
299
236
245
552
1623
3311
6721
4254
687
255
473
358
784
1594
1676
2251
1426
756
299
201
229
469
736
2042
2811
4431
2511
389
73
39
49
59
188
377
1292
4031
3495
587
105
153
387
758
1307
3465
6991
6313
3794
1836
345
382
808
1388
2713
3800
3091
2985
3790
674
81
80
108
229
399
1132
2432
3574
2935
1537
529
485
662
1000
1590
2657
3396
end
gen t = 1820 + _n
tsset t
quietly etsauto y, nomodels
assert "`e(method)'" == "ETS(M,N,N)"
assert reldif(e(ll),   -1026.068773) < 1e-4
assert reldif(e(aicc), 2058.355729) < 1e-4


di as res _n "etsauto: all certification checks passed"
* an extra line to even the total number
