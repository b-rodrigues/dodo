# Provenance notes (added by the Dodo corpus; not part of the upstream repository)

- Source: https://github.com/friosavila/stpackages (directory `csdid2/`), commit
  738defceb5413face7051754b259c82798c67e52, MIT License (copyright Fernando Rios-Avila).
- `lcsdid.mlib` (a compiled Mata library, ~430 KB) is intentionally **not** included: Dodo
  interprets the `.mata` sources (`drdid.mata`, `csdid.mata`, `csdid_stats.mata`) directly,
  exactly as `compiler.do` does before it builds the library.
- `mpdta.dta` is the County Teen Employment panel (Callaway & Sant'Anna 2021) as served by
  the package author's data repository
  (https://friosavila.github.io/playingwithstata/data2/mpdta.dta; the same data is shipped as
  `mpdta` in the R package `did`). It is the dataset used in the upstream README and
  `unit_test.do` (loaded there with `frause mpdta`).
- Ground truth available in this project (all produced by real Stata runs by the package
  author): the result tables printed in `README.md`, and the full-precision `e(b)` / `e(V)`
  matrices asserted in `unit_test.do`.
