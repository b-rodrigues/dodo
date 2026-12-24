# nearmrg: Nearest Match Merging for Stata

`nearmrg` is a Stata command that performs nearest match merging of two datasets based on a numeric variable. It is useful for matching data where keys are not exact, such as dates, timestamps, or measurements with rounding differences.

## Features
- **Nearest Neighbor Matching**: Finds the closest value in the using dataset for every master observation.
- **Directional Matching**: Options for `lower` (nearest value ≤ master) or `upper` (nearest value ≥ master).
- **Exact Match Subsets**: Match within categories using an exact match `varlist`.
- **Distance Calculation**: Optionally save the absolute difference between matched values.
- **Flexible Naming**: Supports different variable names in master and using datasets.
- **Standard Merge Integration**: Passes all standard `merge` options (like `keepusing`, `update`, `replace`).

## Installation
Requires Stata 11 or later.

```stata
ssc install nearmrg
```

To install the development version from this repository instead:

```stata
net install nearmrg, from("https://raw.githubusercontent.com/ericabooth/Nearmrg-stata/main/") replace
discard
which nearmrg
help nearmrg
```

## Syntax
```stata
nearmrg [exact_match_vars] using filename, nearvar(master_var [=using_var]) [options]
```

### Key Options
- `nearvar()`: The numeric variable to match on (Required).
- `limit()`: Maximum absolute distance allowed for a match.
- `lower` / `upper`: Restrict match direction.
- `roundup`: Break distance ties toward the higher value (the default takes the lower one). Only one of `lower`, `upper`, and `roundup` may be given.
- `distance(newvar)`: Create a variable with the match distance.
- `genmatch(newvar)`: Create a variable with the matched value from the using data.
- `type()`: Merge type (default is `m:1`).
- `nokeep`: Drop observations that don't find a match.
- Any `merge` option passes through, such as `keepusing()`, `keep()`, `update`, `replace`, `generate(newvar)`, or `nogenerate`. Spell `genmatch()` in full, because `gen()` is merge's `generate()`.

If the merge itself fails (a bad merge option, or a uniqueness failure under `type(1:1)`), the master data are left unchanged. The closing line reports how many master observations were matched.

### Missing values
A missing `nearvar` (`.` or `.a`-`.z`) never takes part in a match. Master observations with a missing value stay unmatched (`_merge==1`). Using observations with a missing value are left out of the merge, so they do not appear in the result, even as `_merge==2`.

## Changes

- **3.0.3** (November 2026): `generate()` and `nogenerate` set merge's result variable. The closing line counts matched master observations. `nokeep` keeps `update`'s matched codes 4 and 5. The data in memory stay unchanged if the merge cannot finish.
- **3.0.2** (November 2026): a missing `nearvar` value matches nothing, in the master or the using data. Results can differ from 3.0.1 when `nearvar` has missing values.

## Examples

### 1. Match on Nearest Price
```stata
sysuse auto, clear
tempfile subset
preserve
    keep if _n <= 20
    replace price = price + runiform()*100 - 50
    save "`subset'"
restore

nearmrg using "`subset'", nearvar(price) genmatch(price_matched) distance(diff)
```

### 2. Match on Nearest Date within Individuals
```stata
* Suppose master has 'date' and using has 'event_date'
nearmrg person_id using "events.dta", nearvar(date = event_date) lower limit(30)
```

## Companion book

`nearmrg` is used in Chapter 6 of:

Booth, E. A., and E. Teas. January 2027. *Applied Program Evaluation Using Stata:
A Practical Workflow from Data to Deliverables*. Austin, TX: Applied Evidence Press.
<https://ericabooth.github.io/applied-evaluation-stata/>

## Authors
**Eric A. Booth**  
Sr Researcher, Texas 2036  
eric.a.booth@gmail.com  
[https://github.com/ericabooth/Nearmrg-stata](https://github.com/ericabooth/Nearmrg-stata)

*Original package co-authored by Michael Blasnik and Katherine Smith (2003). Eric Booth took over and rewrote the package starting in 2010.*
