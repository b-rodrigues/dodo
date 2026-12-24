# Provenance: csdid3-friosavila

- Source: https://github.com/friosavila/stpackages/tree/main/csdid3
- Commit: `738defceb5413face7051754b259c82798c67e52`
- License: MIT (see `LICENSE`)
- Notes: Includes `.ado`, `.mata`, `.do`, `README.md`, and `ddd_csdid.ipynb`. Compiled `lcsdid.mlib` binary is excluded.
- Status: Upstream `csdid3` is an unfinished WIP sparse-RIF draft of `csdid2` (`csdid.mata` line 100 trailing comma, line 216 undefined `spar`, line 555 stray `end` leaving `spcsdid()` outside `mata:`; `csdid_stats.mata` line 42 missing `()` and line 83 comment `// !! STOPED here for sparse`; `spcsdid.do` line 82 stray `ss`; `INFREG2_eff.do` line 11 stray `ss`). `drdid.mata` loads cleanly, and `ddd_csdid.ipynb` provides real Stata `attgt`/`simple` output tables for `g1 == 0` and `g1 == 1` verified digit-for-digit against `csdid2`.
