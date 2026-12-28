# Stata Data Management Reference Manual example tests

These tests walk the table of contents of the
[Stata 19 Data Management Reference Manual](https://www.stata.com/bookstore/data-management-reference-manual/#contents)
topic by topic. Each topic gets one dedicated test file containing:

1. a test that runs Dodo on the manual's worked example and checks the printed
   output against the manual (the exact manual entry URL is cited in each file);
2. an independent R oracle test that validates the manual's example dataset or
   recomputes the reported results where executable.

These tests describe the manual specification, not Dodo's current behavior. A
failing test marks a real gap or discrepancy and must not be weakened to pass.
Datasets are downloaded on demand from the official Stata Press Stata 19
documentation datasets into the gitignored `data/` directory; entries whose
manual entry has no standalone worked example are recorded as skipped with a
reason.

## Running

```sh
nix develop --command bash -c 'DODO_BIN=$PWD/target/release/dodo Rscript tests/r/manual-data/runner.R'
```

The suite is also a blocking CI job (`.github/workflows/ci.yml`).

## Index

| # | TOC topic | Manual entry | Test file | Status / notes |
| --- | --- | --- | --- | --- |
| 1 | Intro | <https://www.stata.com/manuals/dintro.pdf> | `test-001-dintro.R` | Skipped: No self-contained worked example in the manual entry |
| 2 | Data management | <https://www.stata.com/manuals/ddatamanagement.pdf> | `test-002-ddatamanagement.R` | Skipped: No self-contained worked example in the manual entry |
| 3 | append | <https://www.stata.com/manuals/dappend.pdf> | `test-003-dappend.R` | Manual example (`use even; list; use odd`); R oracle validates the example dataset |
| 4 | assert | <https://www.stata.com/manuals/dassert.pdf> | `test-004-dassert.R` | Manual example (`use "nlswork.dta"; do check; do check, nostop`) using on-demand `nlswork.dta`; R oracle validates the example dataset |
| 5 | assertnested | <https://www.stata.com/manuals/dassertnested.pdf> | `test-005-dassertnested.R` | Manual example (`use "schools.dta"; assertnested district school student; egen tag_district = tag(school district)`) using on-demand `schools.dta`; R oracle validates the example dataset |
| 6 | bcal | <https://www.stata.com/manuals/dbcal.pdf> | `test-006-dbcal.R` | Manual example (`bcal check; bcal dir; bcal describe simple`) using on-demand `sp500.dta`; R oracle validates the example dataset |
| 7 | by | <https://www.stata.com/manuals/dby.pdf> | `test-007-dby.R` | Manual example (`use "autornd.dta"; keep in 1/20; by mpg: egen mean_w = mean(weight)`) using on-demand `autornd.dta`; R oracle validates the example dataset |
| 8 | cd | <https://www.stata.com/manuals/dcd.pdf> | `test-008-dcd.R` | Manual example (`cd; cd city; cd d:`); R oracle validates the example dataset |
| 9 | cf | <https://www.stata.com/manuals/dcf.pdf> | `test-009-dcf.R` | Manual example (`cf _all using mydata; cf _all using mydata; cf _all using mydata, all`); R oracle validates the example dataset |
| 10 | changeeol | <https://www.stata.com/manuals/dchangeeol.pdf> | `test-010-dchangeeol.R` | Manual example (`changeeol orig.txt newcopy.txt, eol(windows); changeeol orig.txt newcopy.txt, eol(unix); changeeol orig.txt newcopy.txt, eol(mac)`); R oracle validates the example dataset |
| 11 | checksum | <https://www.stata.com/manuals/dchecksum.pdf> | `test-011-dchecksum.R` | Manual example (`use auto; save auto; checksum auto.dta`); R oracle validates the example dataset |
| 12 | clear | <https://www.stata.com/manuals/dclear.pdf> | `test-012-dclear.R` | Manual example (`use "bpwide.dta"; list in 1/5; replace bp_after = 145 in 3`) using on-demand `bpwide.dta`; R oracle validates the example dataset |
| 13 | clonevar | <https://www.stata.com/manuals/dclonevar.pdf> | `test-013-dclonevar.R` | Manual example (`use "travel.dta"; describe mode; label list travel`) using on-demand `travel.dta`; R oracle validates the example dataset |
| 14 | codebook | <https://www.stata.com/manuals/dcodebook.pdf> | `test-014-dcodebook.R` | Manual example (`use "educ3.dta"; codebook fips division, all`) using on-demand `educ3.dta`; R oracle validates the example dataset |
| 15 | collapse | <https://www.stata.com/manuals/dcollapse.pdf> | `test-015-dcollapse.R` | Manual example (`use "college.dta"; describe; list, sep(4)`) using on-demand `college.dta`; R oracle validates the example dataset |
| 16 | compare | <https://www.stata.com/manuals/dcompare.pdf> | `test-016-dcompare.R` | Manual example (`use "fullauto.dta"; compare rep77 rep78`) using on-demand `fullauto.dta`; R oracle validates the example dataset |
| 17 | compress | <https://www.stata.com/manuals/dcompress.pdf> | `test-017-dcompress.R` | Manual example (`use "compxmp2.dta"; compress; compress`) using on-demand `compxmp2.dta`; R oracle validates the example dataset |
| 18 | contract | <https://www.stata.com/manuals/dcontract.pdf> | `test-018-dcontract.R` | Manual example (`use "auto2.dta"; contract rep78 foreign; list`) using on-demand `auto2.dta`; R oracle validates the example dataset |
| 19 | copy | <https://www.stata.com/manuals/dcopy.pdf> | `test-019-dcopy.R` | Manual example (`copy orig.dta newcopy.dta; copy mydir\orig.dta .; copy orig.dta ../../`); R oracle validates the example dataset |
| 20 | corr2data | <https://www.stata.com/manuals/dcorr2data.pdf> | `test-020-dcorr2data.R` | Manual example (`use "auto.dta"; regress weight length trunk; matrix list M`); R oracle validates the example dataset |
| 21 | count | <https://www.stata.com/manuals/dcount.pdf> | `test-021-dcount.R` | Manual example (`use "countxmpl.dta"; count; count if sex==3`) using on-demand `countxmpl.dta`; R oracle validates the example dataset |
| 22 | cross | <https://www.stata.com/manuals/dcross.pdf> | `test-022-dcross.R` | Manual example (`input str6 sex; save sex; drop _all`); R oracle validates the example dataset |
| 23 | Data types | <https://www.stata.com/manuals/ddatatypes.pdf> | `test-023-ddatatypes.R` | Skipped: No self-contained worked example in the manual entry |
| 24 | datasignature | <https://www.stata.com/manuals/ddatasignature.pdf> | `test-024-ddatasignature.R` | Manual example (`use auto; datasignature`); R oracle validates the example dataset |
| 25 | Datetime | <https://www.stata.com/manuals/ddatetime.pdf> | `test-025-ddatetime.R` | Skipped: No self-contained worked example in the manual entry |
| 26 | Datetime business calendars | <https://www.stata.com/manuals/ddatetimebusinesscalendars.pdf> | `test-026-ddatetimebusinesscalendars.R` | Manual example (`format mydate %tbsimple; format mydate %tbsimple:CCYY.NN.DD; generate mydate = bofd("simple", regulardate)`); R oracle validates the example dataset |
| 27 | Datetime business calendars creation | <https://www.stata.com/manuals/ddatetimebusinesscalendarscreation.pdf> | `test-027-ddatetimebusinesscalendarscreation.R` | Manual example (`sysdir`); `bcal load` test skipped (depends on local calendar file) |
| 28 | Datetime conversion | <https://www.stata.com/manuals/ddatetimeconversion.pdf> | `test-028-ddatetimeconversion.R` | Manual example (`generate double time_admitted = clock(time_admitted_str, "DMYhms"); format time_admitted %tc; generate date_hired = date(date_hired_str, "MDY")`); R oracle validates the example dataset |
| 29 | Datetime display formats | <https://www.stata.com/manuals/ddatetimedisplayformats.pdf> | `test-029-ddatetimedisplayformats.R` | Manual example (`display period         .; format mytimevar %tc; format mytimevar %tcDDmonCCYY_HH:MM:SS`); R oracle validates the example dataset |
| 30 | Datetime durations | <https://www.stata.com/manuals/ddatetimedurations.pdf> | `test-030-ddatetimedurations.R` | Manual example (`use "ages.dta"; describe; list, abbreviate(12)`) using on-demand `ages.dta`; R oracle validates the example dataset |
| 31 | describe | <https://www.stata.com/manuals/ddescribe.pdf> | `test-031-ddescribe.R` | Manual example (`use "states.dta"; describe, numbers`) using on-demand `states.dta`; R oracle validates the example dataset |
| 32 | destring | <https://www.stata.com/manuals/ddestring.pdf> | `test-032-ddestring.R` | Manual example (`use "destring1.dta"; describe; list`) using on-demand `destring1.dta`; R oracle validates the example dataset |
| 33 | dir | <https://www.stata.com/manuals/ddir.pdf> | `test-033-ddir.R` | Manual example (`dir *.dta; dir *.dta, wide; ls *.dta`); R oracle validates the example dataset |
| 34 | drawnorm | <https://www.stata.com/manuals/ddrawnorm.pdf> | `test-034-ddrawnorm.R` | Manual example (`matrix M = 5, -6, 0.5; matrix V = (9, 5, 2 \ 5 , 4 , 1 \ 2, 1, 1); matrix list M`); R oracle validates the example dataset |
| 35 | drop | <https://www.stata.com/manuals/ddrop.pdf> | `test-035-ddrop.R` | Manual example (`use "census11.dta"; describe; drop pop*`) using on-demand `census11.dta`; R oracle validates the example dataset |
| 36 | ds | <https://www.stata.com/manuals/dds.pdf> | `test-036-dds.R` | Manual example (`use "educ3.dta"; ds`) using on-demand `educ3.dta`; R oracle validates the example dataset |
| 37 | duplicates | <https://www.stata.com/manuals/dduplicates.pdf> | `test-037-dduplicates.R` | Manual example (`use "dupxmpl.dta"; duplicates report; duplicates list`) using on-demand `dupxmpl.dta`; R oracle validates the example dataset |
| 38 | dyngen | <https://www.stata.com/manuals/ddyngen.pdf> | `test-038-ddyngen.R` | Manual example (`generate d1=x1; generate d2=x2; summarize d1 d2`); R oracle validates the example dataset |
| 39 | edit | <https://www.stata.com/manuals/dedit.pdf> | `test-039-dedit.R` | Manual example (`replace mpg = 22.5 in 5`); R oracle validates the example dataset |
| 40 | egen | <https://www.stata.com/manuals/degen.pdf> | `test-040-degen.R` | Manual example (`use "egenxmpl.dta"; egen avg = mean(chol); generate deviation = chol - avg`) using on-demand `egenxmpl.dta`; R oracle validates the example dataset |
| 41 | encode | <https://www.stata.com/manuals/dencode.pdf> | `test-041-dencode.R` | Manual example (`use "hbp2.dta"; regress hbp sex race age_grp; encode sex, gen(gender)`) using on-demand `hbp2.dta`; R oracle validates the example dataset |
| 42 | erase | <https://www.stata.com/manuals/derase.pdf> | `test-042-derase.R` | Manual example (`erase mydata; erase mydata.dta`); R oracle validates the example dataset |
| 43 | expand | <https://www.stata.com/manuals/dexpand.pdf> | `test-043-dexpand.R` | Manual example (`use "expandxmpl.dta"; list; expand n`) using on-demand `expandxmpl.dta`; R oracle validates the example dataset |
| 44 | expandcl | <https://www.stata.com/manuals/dexpandcl.pdf> | `test-044-dexpandcl.R` | Manual example (`use "expclxmpl.dta"; list, sepby(cl); expandcl n, generate(newcl) cluster(cl)`) using on-demand `expclxmpl.dta`; R oracle validates the example dataset |
| 45 | export | <https://www.stata.com/manuals/dexport.pdf> | `test-045-dexport.R` | Skipped: No self-contained worked example in the manual entry |
| 46 | filefilter | <https://www.stata.com/manuals/dfilefilter.pdf> | `test-046-dfilefilter.R` | Manual example (`filefilter macfile.txt winfile.txt, from(\M) to(\W) replace; filefilter auto1.csv auto2.csv, from(\LQ) to("left quote"); filefilter auto1.csv auto2.csv, from(\60h) to("left quote")`); R oracle validates the example dataset |
| 47 | fillin | <https://www.stata.com/manuals/dfillin.pdf> | `test-047-dfillin.R` | Manual example (`use "fillin1.dta"; list; fillin sex race age_group`) using on-demand `fillin1.dta`; R oracle validates the example dataset |
| 48 | format | <https://www.stata.com/manuals/dformat.pdf> | `test-048-dformat.R` | Manual example (`use "census10.dta"; describe; list in 1/8`) using on-demand `census10.dta`; R oracle validates the example dataset |
| 49 | fralias | <https://www.stata.com/manuals/dfralias.pdf> | `test-049-dfralias.R` | Manual example (`use people; frame create uscounties; frame uscounties: use uscounties`); R oracle validates the example dataset |
| 50 | frames intro | <https://www.stata.com/manuals/dframesintro.pdf> | `test-050-dframesintro.R` | Manual example (`use another_dataset                   // you load a dataset; // you do what needs doing; frame change default                   // you switch back`); R oracle validates the example dataset |
| 51 | frames | <https://www.stata.com/manuals/dframes.pdf> | `test-051-dframes.R` | Skipped: No self-contained worked example in the manual entry |
| 52 | frame change | <https://www.stata.com/manuals/dframechange.pdf> | `test-052-dframechange.R` | Manual example (`frames dir; frame change cars; describe`); R oracle validates the example dataset |
| 53 | frame copy | <https://www.stata.com/manuals/dframecopy.pdf> | `test-053-dframecopy.R` | Manual example (`frame copy default counties; frame copy uscounties counties, replace; tempname newframe`); R oracle validates the example dataset |
| 54 | frame create | <https://www.stata.com/manuals/dframecreate.pdf> | `test-054-dframecreate.R` | Manual example (`frame create cars; frame cars: use https://www.stata-press.com/data/r19/auto.dta; frame cars: use auto.dta`); R oracle validates the example dataset |
| 55 | frame drop | <https://www.stata.com/manuals/dframedrop.pdf> | `test-055-dframedrop.R` | Manual example (`frame drop cars`); R oracle validates the example dataset |
| 56 | frame prefix | <https://www.stata.com/manuals/dframeprefix.pdf> | `test-056-dframeprefix.R` | Manual example (`frame create summary; frame summary: use sales; frame summary: list if region=="South"`); R oracle validates the example dataset |
| 57 | frame put | <https://www.stata.com/manuals/dframeput.pdf> | `test-057-dframeput.R` | Manual example (`use "census.dta"; describe; frame pop5: describe`) using on-demand `census.dta`; R oracle validates the example dataset |
| 58 | frame putlabel | <https://www.stata.com/manuals/dframeputlabel.pdf> | `test-058-dframeputlabel.R` | Manual example (`label list; frames dir; frame putlabel agecat, into(f1)`); R oracle validates the example dataset |
| 59 | frame pwf | <https://www.stata.com/manuals/dframepwf.pdf> | `test-059-dframepwf.R` | Manual example (`use "auto.dta"; frame pwf; frame create cars`); R oracle validates the example dataset |
| 60 | frame rename | <https://www.stata.com/manuals/dframerename.pdf> | `test-060-dframerename.R` | Manual example (`frames dir; frame rename default census; frame rename cars automobiles`); R oracle validates the example dataset |
| 61 | frames describe | <https://www.stata.com/manuals/dframesdescribe.pdf> | `test-061-dframesdescribe.R` | Manual example (`clear frames; use "census.dta"; frame rename default census`) using on-demand `census.dta`; R oracle validates the example dataset |
| 62 | frames dir | <https://www.stata.com/manuals/dframesdir.pdf> | `test-062-dframesdir.R` | Manual example (`frames dir`); R oracle validates the example dataset |
| 63 | frget | <https://www.stata.com/manuals/dfrget.pdf> | `test-063-dfrget.R` | Manual example (`use people; frame create uscounties; frame uscounties: use uscounties`); R oracle validates the example dataset |
| 64 | frlink | <https://www.stata.com/manuals/dfrlink.pdf> | `test-064-dfrlink.R` | Manual examples 1 and 3 (`frlink m:1 countyid, frame(txcounty)`; `frlink 1:1 patientid, frame(discharge2)`) using on-demand datasets; R oracle validates linked values |
| 65 | frunalias | <https://www.stata.com/manuals/dfrunalias.pdf> | `test-065-dfrunalias.R` | Manual example (`xpose, clear`); R oracle validates the example dataset |
| 66 | generate | <https://www.stata.com/manuals/dgenerate.pdf> | `test-066-dgenerate.R` | Manual example (`use "genxmpl1.dta"; generate age2=age^2; replace age2=age^2`) using on-demand `genxmpl1.dta`; R oracle validates the example dataset |
| 67 | gsort | <https://www.stata.com/manuals/dgsort.pdf> | `test-067-dgsort.R` | Manual example (`use "auto.dta"; gsort price; list make price in 1/10`); R oracle validates the example dataset |
| 68 | hexdump | <https://www.stata.com/manuals/dhexdump.pdf> | `test-068-dhexdump.R` | Manual example (`hexdump myfile.raw; hexdump myfile.raw, analyze; hexdump bigfile.raw, analyze`); R oracle validates the example dataset |
| 69 | icd | <https://www.stata.com/manuals/dicd.pdf> | `test-069-dicd.R` | Manual example (`use "nhds2010.dta"; keep recid age sex dx1 dx2 dx3; list in 1/10, noobs`) using on-demand `nhds2010.dta`; R oracle validates the example dataset |
| 70 | icd9 | <https://www.stata.com/manuals/dicd9.pdf> | `test-070-dicd9.R` | Manual example (`replace dx3=subinstr(dx3,"-"," ",.); list recid dx1 dx2 dx3 pr1 in 1/5; icd9 check dx1, generate(prob1)`); R oracle validates the example dataset |
| 71 | icd9p | <https://www.stata.com/manuals/dicd9p.pdf> | `test-071-dicd9p.R` | Manual example (`icd9p clean pr1, dots pad; list recid pr1 in 1/5`); R oracle validates the example dataset |
| 72 | icd10 | <https://www.stata.com/manuals/dicd10.pdf> | `test-072-dicd10.R` | Manual example (`use "australia10.dta"; list in 1/10, sepby(cause) noobs; icd10 check cause, generate(prob)`) using on-demand `australia10.dta`; R oracle validates the example dataset |
| 73 | icd10cm | <https://www.stata.com/manuals/dicd10cm.pdf> | `test-073-dicd10cm.R` | Manual example (`icd10cm check diag1, version(2016) summary; icd10cm check diag1 if use10==1, version(2016)`); R oracle validates the example dataset |
| 74 | icd10pcs | <https://www.stata.com/manuals/dicd10pcs.pdf> | `test-074-dicd10pcs.R` | Manual example (`icd10pcs check proc1, version(2016)`); R oracle validates the example dataset |
| 75 | import | <https://www.stata.com/manuals/dimport.pdf> | `test-075-dimport.R` | Manual example (`type example1.raw, showtabs; import delimited a b c name gender using example1`); R oracle validates the example dataset |
| 76 | import dbase | <https://www.stata.com/manuals/dimportdbase.pdf> | `test-076-dimportdbase.R` | Manual example (`use "autornd.dta"; export dbase auto.dbf; import dbase auto, clear`) using on-demand `autornd.dta`; R oracle validates the example dataset |
| 77 | import delimited | <https://www.stata.com/manuals/dimportdelimited.pdf> | `test-077-dimportdelimited.R` | Manual example (`import delimited "auto"; list`); R oracle validates the example dataset |
| 78 | import excel | <https://www.stata.com/manuals/dimportexcel.pdf> | `test-078-dimportexcel.R` | Manual example (`use "auto.dta"; export excel auto, firstrow(variables); import excel auto.xlsx, firstrow clear`); R oracle validates the example dataset |
| 79 | import fred | <https://www.stata.com/manuals/dimportfred.pdf> | `test-079-dimportfred.R` | Manual example (`fredsearch us dollar yen exchange rate monthly; import fred EXJPUS; describe`); R oracle validates the example dataset |
| 80 | import haver | <https://www.stata.com/manuals/dimporthaver.pdf> | `test-080-dimporthaver.R` | Manual example (`use my_desc_file, clear; describe; keep if frequency=="Monthly" & strpos(description,"Yield")`); R oracle validates the example dataset |
| 81 | import haverdirect | <https://www.stata.com/manuals/dimporthaverdirect.pdf> | `test-081-dimporthaverdirect.R` | Manual example (`use my_desc_file, clear; describe; keep if frequency=="Quarterly" & strpos(description,"Goods")`); R oracle validates the example dataset |
| 82 | import parquet | <https://www.stata.com/manuals/dimportparquet.pdf> | `test-082-dimportparquet.R` | Manual example (`copy https://www.stata.com/examples/auto.parquet .; import parquet using auto, clear`); R oracle validates the example dataset |
| 83 | import sas | <https://www.stata.com/manuals/dimportsas.pdf> | `test-083-dimportsas.R` | Manual example (`copy https://www.stata.com/sampledata/auto.sas7bdat auto.sas7bdat; copy https://www.stata.com/sampledata/formats.sas7bcat formats.sas7bcat; import sas auto.sas7bdat`); R oracle validates the example dataset |
| 84 | import sasxport5 | <https://www.stata.com/manuals/dimportsasxport5.pdf> | `test-084-dimportsasxport5.R` | Manual example (`use "auto.dta"; export sasxport5 make mpg weight using auto_sub; export sasxport5 auto, rename`); R oracle validates the example dataset |
| 85 | import sasxport8 | <https://www.stata.com/manuals/dimportsasxport8.pdf> | `test-085-dimportsasxport8.R` | Manual example (`use "auto.dta"; export sasxport8 auto; export sasxport8 make mpg weight using auto_sub`); R oracle validates the example dataset |
| 86 | import spss | <https://www.stata.com/manuals/dimportspss.pdf> | `test-086-dimportspss.R` | Manual example (`copy https://www.stata.com/sampledata/auto.sav auto.sav; import spss auto; describe`); R oracle validates the example dataset |
| 87 | infile (fixed format) | <https://www.stata.com/manuals/dinfilefixedformat.pdf> | `test-087-dinfilefixedformat.R` | Manual example (`infile using highway; list`); R oracle validates the example dataset |
| 88 | infile (free format) | <https://www.stata.com/manuals/dinfilefreeformat.pdf> | `test-088-dinfilefreeformat.R` | Manual example (`infile acc_rate spdlimit acc_pts using highway; list`); R oracle validates the example dataset |
| 89 | infix (fixed format) | <https://www.stata.com/manuals/dinfixfixedformat.pdf> | `test-089-dinfixfixedformat.R` | Manual example (`infix using highway; list; infix id 1-6      str name 7-36    age 38-39     str sex 41   using employee.raw`); R oracle validates the example dataset |
| 90 | input | <https://www.stata.com/manuals/dinput.pdf> | `test-090-dinput.R` | Manual example (`input; input acc_rate spdlimit; list`); R oracle validates the example dataset |
| 91 | insobs | <https://www.stata.com/manuals/dinsobs.pdf> | `test-091-dinsobs.R` | Manual example (`clear; insobs 100`); R oracle validates the example dataset |
| 92 | inspect | <https://www.stata.com/manuals/dinspect.pdf> | `test-092-dinspect.R` | Manual example (`use "auto.dta"; inspect mpg`); R oracle validates the example dataset |
| 93 | ipolate | <https://www.stata.com/manuals/dipolate.pdf> | `test-093-dipolate.R` | Manual example (`use "ipolxmpl1.dta"; list, sep(0); ipolate y x, gen(y1)`) using on-demand `ipolxmpl1.dta`; R oracle validates the example dataset |
| 94 | isid | <https://www.stata.com/manuals/disid.pdf> | `test-094-disid.R` | Manual example (`use "auto.dta"; isid mpg; sort mpg`); R oracle validates the example dataset |
| 95 | jdbc | <https://www.stata.com/manuals/djdbc.pdf> | `test-095-djdbc.R` | Manual example (`jdbc connect, jar("mysql-connector-java-8.0.22.jar") driverclass("com.mysql.cj.jdbc.Driver") url("jdbc:mysql://localhost:3306/myDB") user("stata") password("stata_pass")`); R oracle validates the example dataset |
| 96 | joinby | <https://www.stata.com/manuals/djoinby.pdf> | `test-096-djoinby.R` | Manual example (`use "child.dta"; describe; list`) using on-demand `child.dta`; R oracle validates the example dataset |
| 97 | label | <https://www.stata.com/manuals/dlabel.pdf> | `test-097-dlabel.R` | Manual example (`use "hbp4.dta"; describe; label define yesno 0 "No" 1 "Yes"`) using on-demand `hbp4.dta`; R oracle validates the example dataset |
| 98 | label language | <https://www.stata.com/manuals/dlabellanguage.pdf> | `test-098-dlabellanguage.R` | Manual example (`label language languagename; label data "1978 automobile data"; label variable foreign "Car type"`); R oracle validates the example dataset |
| 99 | labelbook | <https://www.stata.com/manuals/dlabelbook.pdf> | `test-099-dlabelbook.R` | Manual example (`use "labelbook1.dta"; labelbook agree5 divlabor noyes; use "labelbook2.dta"`) using on-demand `labelbook1.dta`; R oracle validates the example dataset |
| 100 | list | <https://www.stata.com/manuals/dlist.pdf> | `test-100-dlist.R` | Manual example (`use "auto.dta"; list in 1/2; list make mpg weight displ rep78 in 1/5`); R oracle validates the example dataset |
| 101 | lookfor | <https://www.stata.com/manuals/dlookfor.pdf> | `test-101-dlookfor.R` | Manual example (`use "nlswork.dta"; lookfor code; lookfor married`) using on-demand `nlswork.dta`; R oracle validates the example dataset |
| 102 | memory | <https://www.stata.com/manuals/dmemory.pdf> | `test-102-dmemory.R` | Manual example (`use "auto.dta"; memory`); R oracle validates the example dataset |
| 103 | merge | <https://www.stata.com/manuals/dmerge.pdf> | `test-103-dmerge.R` | Manual example (`use "autosize.dta"; list; use "autoexpense.dta"`) using on-demand `autosize.dta`; R oracle validates the example dataset |
| 104 | Missing values | <https://www.stata.com/manuals/dmissingvalues.pdf> | `test-104-dmissingvalues.R` | Quick-reference ordering and filter expressions (`list if age > 60 & age < .`; `list if age >= .`) with synthetic age values; R oracle documents missing encoding |
| 105 | mkdir | <https://www.stata.com/manuals/dmkdir.pdf> | `test-105-dmkdir.R` | Manual example (`mkdir myproj; mkdir c:\projects\myproj; mkdir "c:\My Projects\Project 1"`); R oracle validates the example dataset |
| 106 | mvencode | <https://www.stata.com/manuals/dmvencode.pdf> | `test-106-dmvencode.R` | Manual example (`use "auto.dta"; mvencode _all, mv(1); mvencode _all, mv(999)`); R oracle validates the example dataset |
| 107 | notes | <https://www.stata.com/manuals/dnotes.pdf> | `test-107-dnotes.R` | Manual example (`use "auto.dta"; notes; note mpg: is the 44 a mistake?     Ask Bob.`); R oracle validates the example dataset |
| 108 | obs | <https://www.stata.com/manuals/dobs.pdf> | `test-108-dobs.R` | Manual example (`drop _all; set obs 100; generate x = _n`); R oracle validates the example dataset |
| 109 | odbc | <https://www.stata.com/manuals/dodbc.pdf> | `test-109-dodbc.R` | Manual example (`odbc list`); R oracle validates the example dataset |
| 110 | order | <https://www.stata.com/manuals/dorder.pdf> | `test-110-dorder.R` | Manual example (`use "auto4.dta"; describe; order make mpg`) using on-demand `auto4.dta`; R oracle validates the example dataset |
| 111 | outfile | <https://www.stata.com/manuals/doutfile.pdf> | `test-111-doutfile.R` | Manual example (`list; outfile using employee; type employee.raw`); R oracle validates the example dataset |
| 112 | pctile | <https://www.stata.com/manuals/dpctile.pdf> | `test-112-dpctile.R` | Manual example (`use "auto.dta"; pctile pct = mpg, nq(10); list pct in 1/10`); R oracle validates the example dataset |
| 113 | putmata | <https://www.stata.com/manuals/dputmata.pdf> | `test-113-dputmata.R` | Manual example (`use "auto.dta", clear; regress mpg weight displacement; putmata y=mpg X=(weight displacement 1)`); R oracle validates the example dataset |
| 114 | range | <https://www.stata.com/manuals/drange.pdf> | `test-114-drange.R` | Manual example (`range x 0 12.56 100; generate y = exp(-x/6)*sin(x); scatter y x, yline(0) ytitle(y = exp(-x/6) sin(x))`); R oracle validates the example dataset |
| 115 | recast | <https://www.stata.com/manuals/drecast.pdf> | `test-115-drecast.R` | Manual example (`use "auto.dta"; describe headroom; recast int headroom`); R oracle validates the example dataset |
| 116 | recode | <https://www.stata.com/manuals/drecode.pdf> | `test-116-drecode.R` | Manual example (`use "recodexmpl.dta"; label list pparty; recode polpref (1 5 11 = 1 left) (2 3 = 2 center) (4 6/10 12 = 3 right), gen(polpref3)`) using on-demand `recodexmpl.dta`; R oracle validates the example dataset |
| 117 | rename | <https://www.stata.com/manuals/drename.pdf> | `test-117-drename.R` | Manual example (`use "renamexmpl.dta"; describe; rename exp experience`) using on-demand `renamexmpl.dta`; R oracle validates the example dataset |
| 118 | rename group | <https://www.stata.com/manuals/drenamegroup.pdf> | `test-118-drenamegroup.R` | Manual example (`skip the corresponding text in old`); R oracle validates the example dataset |
| 119 | reshape | <https://www.stata.com/manuals/dreshape.pdf> | `test-119-dreshape.R` | Manual example (`use "reshape1.dta"; list; reshape long inc ue, i(id) j(year)`) using on-demand `reshape1.dta`; R oracle validates the example dataset |
| 120 | rmdir | <https://www.stata.com/manuals/drmdir.pdf> | `test-120-drmdir.R` | Manual example (`rmdir myproj; rmdir c:\projects\myproj; rmdir "c:\My Projects\Project 1"`); R oracle validates the example dataset |
| 121 | sample | <https://www.stata.com/manuals/dsample.pdf> | `test-121-dsample.R` | Manual example (`use "nlswork.dta"; describe, short; sample 10`) using on-demand `nlswork.dta`; R oracle validates the example dataset |
| 122 | save | <https://www.stata.com/manuals/dsave.pdf> | `test-122-dsave.R` | Manual example (`describe; save hiway; describe`); R oracle validates the example dataset |
| 123 | separate | <https://www.stata.com/manuals/dseparate.pdf> | `test-123-dseparate.R` | Manual example (`use "auto.dta"; separate mpg, by(foreign); list mpg* foreign`); R oracle validates the example dataset |
| 124 | shell | <https://www.stata.com/manuals/dshell.pdf> | `test-124-dshell.R` | Manual example (`winexec notepad; winexec notepad c:\docs\myfile.txt; winexec c:\windows\notepad c:\docs\myfile.txt`); R oracle validates the example dataset |
| 125 | snapshot | <https://www.stata.com/manuals/dsnapshot.pdf> | `test-125-dsnapshot.R` | Manual example (`use "auto.dta"; snapshot save, label("before changes"); generate gpm = 1/mpg`); R oracle validates the example dataset |
| 126 | sort | <https://www.stata.com/manuals/dsort.pdf> | `test-126-dsort.R` | Manual example (`use "auto.dta"; keep make mpg weight; sort mpg, stable`); R oracle validates the example dataset |
| 127 | split | <https://www.stata.com/manuals/dsplit.pdf> | `test-127-dsplit.R` | Manual example (`split var1, destring; split address, p(@); egen machinename = ends(address), tail p(@)`); R oracle validates the example dataset |
| 128 | splitsample | <https://www.stata.com/manuals/dsplitsample.pdf> | `test-128-dsplitsample.R` | Manual example (`set obs 101; splitsample, generate(svar); tabulate svar`); R oracle validates the example dataset |
| 129 | stack | <https://www.stata.com/manuals/dstack.pdf> | `test-129-dstack.R` | Manual example (`use "stackxmpl.dta"; list; stack a b         c d, into(e f) clear`) using on-demand `stackxmpl.dta`; R oracle validates the example dataset |
| 130 | statsby | <https://www.stata.com/manuals/dstatsby.pdf> | `test-130-dstatsby.R` | Manual example (`use "auto2.dta"; statsby _b, by(foreign) verbose nodots: regress price weight length mpg; list`) using on-demand `auto2.dta`; R oracle validates the example dataset |
| 131 | sysuse | <https://www.stata.com/manuals/dsysuse.pdf> | `test-131-dsysuse.R` | Manual example (`sysuse dir; sysuse lifeexp; notes`) using on-demand `lifeexp.dta`; R oracle validates the example dataset |
| 132 | type | <https://www.stata.com/manuals/dtype.pdf> | `test-132-dtype.R` | Manual example (`type sunspots.raw; type sunspots.raw, showtabs`); R oracle validates the example dataset |
| 133 | unicode | <https://www.stata.com/manuals/dunicode.pdf> | `test-133-dunicode.R` | Skipped: No self-contained worked example in the manual entry |
| 134 | unicode collator | <https://www.stata.com/manuals/dunicodecollator.pdf> | `test-134-dunicodecollator.R` | Manual syntax and pattern forms (`unicode collator list all/en/zu` and wildcard patterns) |
| 135 | unicode convertfile | <https://www.stata.com/manuals/dunicodeconvertfile.pdf> | `test-135-dunicodeconvertfile.R` | Manual example (`unicode convertfile data.csv data_utf8.csv, srcencoding(ISO-8859-1); unicode convertfile utf32file.txt utf16file.txt, srcencoding(UTF-32) dstencoding(UTF-16) srccallback(skip)`); R oracle validates the example dataset |
| 136 | unicode encoding | <https://www.stata.com/manuals/dunicodeencoding.pdf> | `test-136-dunicodeencoding.R` | Manual example (`unicode encoding list Windows-1252; unicode encoding list *windows*; unicode encoding alias ibm-913_P100-2000`); R oracle validates the example dataset |
| 137 | unicode locale | <https://www.stata.com/manuals/dunicodelocale.pdf> | `test-137-dunicodelocale.R` | Manual example (`display c(locale_icudflt)`); R oracle validates the example dataset |
| 138 | unicode translate | <https://www.stata.com/manuals/dunicodetranslate.pdf> | `test-138-dunicodetranslate.R` | Manual example (`unicode analyze myfile.dta; unicode encoding set encoding; unicode translate myfile.dta`); R oracle validates the example dataset |
| 139 | use | <https://www.stata.com/manuals/duse.pdf> | `test-139-duse.R` | Manual example (`use hiway`); R oracle validates the example dataset |
| 140 | varmanage | <https://www.stata.com/manuals/dvarmanage.pdf> | `test-140-dvarmanage.R` | Manual syntax (`varmanage`) accepted headlessly without altering data |
| 141 | vl | <https://www.stata.com/manuals/dvl.pdf> | `test-141-dvl.R` | Manual example (`use "auto.dta"; vl set; vl list, minimum maximum observations`); R oracle validates the example dataset |
| 142 | vl create | <https://www.stata.com/manuals/dvlcreate.pdf> | `test-142-dvlcreate.R` | Manual example (`vl create myxvars = (x1-x100); vl create indepvars = myxvars; vl modify indepvars = myxvars + othervars`); R oracle validates the example dataset |
| 143 | vl drop | <https://www.stata.com/manuals/dvldrop.pdf> | `test-143-dvldrop.R` | Manual example (`vl drop myname; vl drop vluncertain; vl clear, system`); R oracle validates the example dataset |
| 144 | vl list | <https://www.stata.com/manuals/dvllist.pdf> | `test-144-dvllist.R` | Manual example (`use "auto.dta"; vl set, nonotes; vl list`); R oracle validates the example dataset |
| 145 | vl rebuild | <https://www.stata.com/manuals/dvlrebuild.pdf> | `test-145-dvlrebuild.R` | Manual example (`vl rebuild; vl rebuild; drop varlist`); R oracle validates the example dataset |
| 146 | vl set | <https://www.stata.com/manuals/dvlset.pdf> | `test-146-dvlset.R` | Manual example (`vl move (q31) vlcategorical; vl move vluncertain vlcategorical; vl move vluncertain vlother`); R oracle validates the example dataset |
| 147 | webuse | <https://www.stata.com/manuals/dwebuse.pdf> | `test-147-dwebuse.R` | Manual example (`use "lifeexp.dta"; use "lifeexp.dta"; webuse lifeexp`) using on-demand `lifeexp.dta`; R oracle validates the example dataset |
| 148 | xpose | <https://www.stata.com/manuals/dxpose.pdf> | `test-148-dxpose.R` | Manual example (`use "xposexmpl.dta"; list; xpose, clear varname`) using on-demand `xposexmpl.dta`; R oracle validates the example dataset |
| 149 | zipfile | <https://www.stata.com/manuals/dzipfile.pdf> | `test-149-dzipfile.R` | Manual example (`zipfile *.dta, saving(myfiles); zipfile ???/*.dta, saving(myfiles, replace)`); R oracle validates the example dataset |
| 150 | Datetime relative dates | <https://www.stata.com/manuals/ddatetimerelativedates.pdf> | `test-150-ddatetimerelativedates.R` | Manual example (`use "birthdays.dta"; birthday(); nextbirthday(); daysinmonth(); isleapyear(); isleapsecond(); firstweekdayofmonth()`) using on-demand `birthdays.dta`; R oracle recomputes leap-year and birthday rules |
| 151 | Datetime values from other software | <https://www.stata.com/manuals/ddatetimevaluesfromothersoftware.pdf> | `test-151-ddatetimevaluesfromothersoftware.R` | Manual Excel example (`import delimited "exceldates.txt"; generate bdate + td(30dec1899)`), technical note, and SAS/SPSS/R/Unix conversion formulas; R oracle verifies base dates and Excel serial conversions |
| 152 | frames modify | <https://www.stata.com/manuals/dframesmodify.pdf> | `test-152-dframesmodify.R` | Manual example (`frames modify using myframeset, add(housing, replace)`) and quick-start `add()`/`drop()` using on-demand `census.dta` and `hsng.dta`; R oracle validates the source frames |
| 153 | frames reset | <https://www.stata.com/manuals/dframesreset.pdf> | `test-153-dframesreset.R` | Manual example (`frames dir; frames reset; frames dir`) and `clear frames` synonym using on-demand `census.dta`, `auto.dta`, and `nlswork.dta`; R oracle validates frame dimensions |
| 154 | frames save | <https://www.stata.com/manuals/dframessave.pdf> | `test-154-dframessave.R` | Manual examples 1 and 2 (`frames save myframeset, frames(census housing) replace; frames save myframeset, frames(housing) linked replace`) including `relaxed` error using on-demand `census.dta` and `hsng.dta`; R oracle validates the source frames |
| 155 | frames use | <https://www.stata.com/manuals/dframesuse.pdf> | `test-155-dframesuse.R` | Manual example 1 (`frames save myframeset, frames(census housing) replace; clear all; frames use myframeset`), conflict error, `clear`, `replace`, and `frames()` options using on-demand `census.dta` and `hsng.dta`; R oracle validates the stored frames |
