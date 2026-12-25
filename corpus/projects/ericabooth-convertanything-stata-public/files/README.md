# convertanything

**One Stata command to turn a folder of mixed-format files into `.dta` datasets.**

Version 1.3.2 (11 December 2026).

`convertanything` picks the right importer for each file (`import delimited`, `import excel`, `use`, `infile`) and saves the result as a `.dta`. Point it at a single file, a folder, or a whole nested tree.

```stata
convertanything using "raw", recursive saving("converted") ///
    allsheets cleannames destring compress clear replace
```

That line walks `raw/`, mirrors its folder tree into `converted/`, saves every Excel worksheet as its own `.dta`, makes every variable name lowercase and Stata-legal, converts numeric-looking text to numbers (keeping ID-like codes as text), and compresses the result.

---

## What it does

- **Reads seven types.** `.csv`, `.txt`, `.tab`, `.xls`, `.xlsx`, `.dta`, and `.raw` (a Stata dictionary file, or a rectangle of blank-separated values like `outfile` writes).
- **Mirrors the tree.** With `recursive` and `saving()`, `raw/2019/file.xls` becomes `converted/2019/file.dta`. The `saving()` folder is never walked into, even when it is inside the source tree.
- **Reports every file.** Each file ends as saved, skipped or failed. Skips and failures always print with a reason, a summary line always prints, and the counts and file lists are returned in `r()`. One bad file never stops a folder run.
- **Keeps outputs distinct.** `survey.csv` and `survey.xlsx` in one folder become `survey_csv.dta` and `survey_xlsx.dta`. Worksheet names that clean to the same name get `_2`, `_3`. A `.dta` in the source folder that `convertanything` did not write is never overwritten, even with `replace`.
- **Reads text safely.** Before a `.csv`, `.txt` or `.tab` file is imported, it is scanned for the silent-loss problems below, and a note naming the file is printed for each problem found:
  - **Encoding.** Text is read as UTF-8 by default. A file that is not valid UTF-8 (latin1 or Windows text, where `Peñitas` would become `Peitas`) is read as `latin1` or `windows-1252` instead. A file that mixes encodings, or is read with `encoding(utf-8)` despite invalid bytes, gets a warning that those bytes are dropped. Any `encoding()` you give is used as given.
  - **Header row.** The first row is the header, even when every column is text. If every field of the first row is a number, the file is read as having no header (`v1`, `v2`, ...). Uncertain cases (some numbers and some text, empty or quoted fields, uneven rows) keep the first row as names, with a note. `firstrow` forces a header (years as column names); `nofirstrow` forces none.
  - **Code columns.** Columns of zero-padded codes (`00501`, `001`, `01`) stay text instead of becoming 501, 1, 1, even without `destring`.

  Quoted fields may contain line breaks. A stray unmatched quote (an inch mark, as in `1,5" screen,10`) is caught by the stray-quote rule below.
- **Handles awkward paths.** Spaces, `$`, and backquotes in file, folder, and sheet names are fine. On Windows, backslash paths work and `saving("C:\out\")` is safe. A leading `~` is expanded from your home folder.
- **Ignores clutter.** Extensions match without regard to case (`FILE.CSV`). macOS `._*` files and Excel lock files (`~$*.xls`, `~$*.xlsx`, `~$*.xlsm`) are ignored; other `~$` files, such as `~$notes.csv`, are converted. `_converted/` and `_archive/` are skipped by default in recursive mode.

---

## Install

```stata
ssc install convertanything
```

To install the development version from this repository instead:

```stata
net install convertanything, from("https://raw.githubusercontent.com/ericabooth/convertanything-stata-public/main/") replace
discard
which convertanything
help convertanything
```

Requires Stata 16 or later.

---

## Quick examples

**Single file, fully cleaned:**

```stata
convertanything using "mydata.csv", replace clear cleannames destring compress
```

**One folder, CSV files only, flat output:**

```stata
convertanything using "downloads", extension(csv) ///
    saving("stata_data") replace clear
```

**Recursive, with progress lines:**

```stata
convertanything using "Downloads/Raw_Data", recursive ///
    saving("Downloads/Stata_Data") verbose replace clear compress destring
```

**Rerun after new files arrive** (outputs that exist are skipped, so only new files are converted):

```stata
convertanything using "raw", recursive saving("converted") clear
display r(N_converted) " converted, " r(N_skipped) " skipped, " r(N_failed) " failed"
```

**A Windows-encoded CSV without a header row:**

```stata
convertanything using "old export.csv", encoding(windows-1252) nofirstrow replace clear
```

**A CSV whose column names are years** (otherwise a first row of numbers is read as data):

```stata
convertanything using "by_year.csv", firstrow replace clear
```

---

## Options

| Option | What it does |
| --- | --- |
| `saving(folder)` | Destination folder, created with any missing parents. Omit it to save next to each source file. |
| `recursive` | Also convert subfolders; with `saving()`, mirror the tree. Without `using`, starts in the current folder. |
| `skip(names)` | Subfolder names not to enter. Default `_converted _archive`. Matching ignores case. Any `skip()` replaces the default; `skip("")` enters every folder. Quote a name with spaces among others: `skip("my folder" _archive)`. |
| `extension(list)` | Folder mode only: convert only these types, e.g. `extension(csv xlsx)`. `xls` and `xlsx` are separate types. |
| `allsheets` | Every Excel worksheet becomes its own `.dta`, named `file_sheet.dta` (sheet name passed through `strtoname()`). |
| `nofirstrow` | The first row is data, not variable names (Excel and text files). Turns off the header check. |
| `firstrow` | Text files: the first row is variable names even if every field is a number. Turns off the header check. Cannot be combined with `nofirstrow`. |
| `encoding(name)` | Encoding of csv/txt/tab files. Default `utf-8`; without `encoding()`, a file that is not valid UTF-8 is read as `latin1` or `windows-1252` with a note. A given `encoding()` is always used. |
| `strictquotes` | Text files: skip the stray-quote rule and keep strict quote binding, with no fallback (a file strict binding cannot read fails). |
| `cleannames` | Lowercase, Stata-legal, unique variable names. A name that is already clean is kept; the variable that must be renamed gets the suffix. With `id` then `ID`, the later `ID` becomes `id_2`; with `ID` then `id`, the earlier `ID` becomes `id_2`. |
| `destring` | Convert numeric-looking text to numbers, removing `$` and thousands commas. Text with a leading zero (`00123`) or more than 15 digits is kept as text, and so is text with odd commas (`1,5`) or `%` on only some values. Columns where every value ends in `%` are divided by 100. Prints what it converted and what it kept. (Zero-padded code columns of text files stay text even without `destring`.) |
| `compress` | `compress` before saving. |
| `replace` | Overwrite existing outputs. Without it, files whose output exists are skipped. In the source folder, only a `.dta` that `convertanything` wrote from the same source is overwritten. |
| `clear` | Allow replacing changed data in memory (otherwise r(4), as with `use`). |
| `verbose` | One line per file, worksheet, and saved `.dta`. |

## Stored results

| Result | Meaning |
| --- | --- |
| `r(N_files)` | Source files considered (not counting `.dta` files left in place) |
| `r(N_converted)` | Source files with at least one dataset saved |
| `r(N_saved)` | `.dta` files written (worksheets count separately) |
| `r(N_skipped)` | Source files skipped |
| `r(N_failed)` | Source files that could not be converted |
| `r(N_inplace)` | Folder mode: `.dta` files already in their output folder |
| `r(saved)`, `r(skipped)`, `r(failed)` | The files, each in compound quotes |

`r(N_files)` = `r(N_converted)` + `r(N_skipped)` + `r(N_failed)`. A summary line with the same counts always prints.

See `help convertanything` for the full reference, including the naming rules, the text-file checks, the skip rules and return codes.

---

## Behavior notes

- **Without `saving()`**, outputs are saved next to their sources. With `recursive` this fills the raw tree with `.dta` files, so use `saving()` for anything serious.
- **A `.dta` source without `saving()`** is left as is.
- **Tags and reruns over version 1.2 outputs.** Every output records its source in the characteristic `_dta[convertanything]` (for example `survey.csv`, or `book.xlsx|Sheet 1` with `allsheets`). In the source folder, an existing `.dta` is replaced only if its tag shows it was written from the same source. Outputs written by version 1.2 have no tag and cannot be told apart from your own datasets, so a rerun in place keeps them and saves the new output as `name_ext.dta` beside them, with a note that says why. Later reruns update `name_ext.dta`. To go back to plain names, move or delete the old `name.dta` files and rerun with `replace`, or write to a separate folder with `saving()`, where `replace` overwrites whatever is there. There is no option to overwrite untagged files in the source folder.
- **Folder mode returns 0** when it has finished, even if some files failed; check `r(N_failed)`. For a single file, a file that is not converted is an error.
- **Memory:** when the command ends, the last dataset read is in memory.
- **`.raw` files** must start with a Stata dictionary (read with `infile using`) or be a rectangle of values separated by blanks, tabs or commas (read free-format as `v1`, `v2`, ..., numeric where every value is a number). Fixed-column data without a dictionary, ragged rows and empty files are reported as failed (r(610)) with a reason.
- **Stray quotes.** Text files are read with `bindquote(strict)`, so a quoted field may contain the delimiter or a line break. Strict binding also treats one stray unmatched double quote (an inch mark, as in `1,5" screen,10`) as the start of a quoted field, so later rows can fold into one cell with no error. Unless `strictquotes` is given, `convertanything` applies one rule, shared with `combineall` and `cxchangelog`:
  - If no string cell contains a line break, the strict result is kept (one read of the file, nothing printed).
  - Otherwise each cell with a line break is split at its line breaks. A line after the first looks like a data row when it contains at least k-1 delimiters, where k is the number of columns of the strict read and the delimiter is the one of comma, tab, semicolon, or pipe that splits the file's first line into k fields. When k <= 2, the line must also start with an id-like token (digits, optionally after up to four letters and a `_` or `-`, such as `17`, `Q12`, `id_003`, or `2024-001`), and the file's first column must contain such values.
  - If any line looks like a data row, a `WARNING` note names the file, the row and column of the strict read where the joined cell starts, and the strict and loose row counts, and the loose result is saved. Every row survives, but the cell containing the stray quote runs to the end of its line, so repair that line upstream.
  - If none does, the line breaks are genuine multi-line text: the strict result is kept and nothing is printed.

  A file with both a genuine multi-line field and a stray quote gets the warning and the loose result (the stray-quote reading wins, so the multi-line field splits too). A genuine multi-line field whose later line happens to contain k-1 delimiters (two commas in a three-column file) is also read as a stray quote; use `strictquotes` for such a file.
- **Large text files** are scanned for encoding and code columns in their first 64 MB; give `encoding()` or `destring` to be safe with bigger files.

---

## Changelog

- **1.3.2** (2026-12-11): text files that have a header row and no data rows are read once, with or without `destring`.
- **1.3.1** (2026-11-09): text files follow the stray-quote rule above. New option `strictquotes` keeps strict binding with no fallback.
- **1.3** (2026-11-09): files are listed before anything is written, every file gets a status and a reason, and counts go to `r()`. New options `encoding()`, `firstrow`, and `nofirstrow`.

### Moving from version 1.2

Calls written for 1.2 run unchanged, and results can differ. The help file lists every difference. In short:

- Text files are read as UTF-8. A file that is not valid UTF-8 is read as latin1 or windows-1252 with a note.
- The first row is the header by default. A first row of numbers only is read as data, with a note.
- Zero-padded code columns stay text.
- Sources with the same name get suffixed outputs, every output is tagged, and an untagged `.dta` file in the source folder (including a 1.2 output) is never overwritten.
- An existing output is skipped unless you give `replace`, and the run goes on.
- Without `clear`, changed data in memory stop the run with r(4) before anything is written.
- Excel lock files and AppleDouble files are ignored, extensions match regardless of case, and `recursive` never enters `saving()`.
- `destring` keeps ID-like text, and `cleannames` resolves collisions with suffixes.

---

## Testing

`test_convertanything.do` builds its fixtures in a scratch folder, runs 29 tests, and removes the folder again, using only Stata and Mata (no shell commands). Tests 22 to 29 cover the header check, encoding detection, reruns over 1.2 outputs, code columns, lock files, `cleannames` order, the stray-quote rule (multi-line answer, stray inch mark, both in one file, clean file, tab-delimited files), and a header-only file. It passes on Stata 16.1 and StataNow 19.5:

```stata
do test_convertanything.do "/path/to/package" "/path/to/scratch"
```

The run passes when the log ends with `ALL TESTS PASSED`.

---

## Companion book

`convertanything` is used in Chapter 4 of:

Booth, E. A., and E. Teas. January 2027. *Applied Program Evaluation Using Stata:
A Practical Workflow from Data to Deliverables*. Austin, TX: Applied Evidence Press.
<https://ericabooth.github.io/applied-evaluation-stata/>

## Author

Eric A. Booth, Sr Researcher, Texas 2036 (eric.a.booth@gmail.com).

Issues and PRs welcome.
