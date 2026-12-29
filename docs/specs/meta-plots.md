# Command spec: `[META]` graphics (`meta forestplot`, `meta funnelplot`, `meta galbraithplot`, `meta labbeplot`, `estat bubbleplot`)

- **Manual references:**
  - <https://www.stata.com/manuals/metametaforestplot.pdf>
  - <https://www.stata.com/manuals/metametafunnelplot.pdf>
  - <https://www.stata.com/manuals/metametagalbraithplot.pdf>
  - <https://www.stata.com/manuals/metametallabbeplot.pdf>
  - <https://www.stata.com/manuals/metaestatbubbleplot.pdf>
- **Status in Dodo:** `implemented`
- **Class:** graphics commands (render SVG to `last_graph_svg`, `named_graphs`, and `saving(..., replace)`)

## Summary

| Command | Purpose | Key options |
| --- | --- | --- |
| `meta forestplot` | Forest plot of individual studies, weights, pooled diamond(s), and optional custom columns | `subgroup()`, `cumulative()`, `sort()`, `columnopts()`, `eform`, `crop()`, `name()`, `saving()` |
| `meta funnelplot` | Funnel plot (defaulting to common-effect IV reference line for non-psychometric data) | `metric(se\|invse\|var\|invvar)`, `contours()`, `random()`/`common()`/`fixed()`, `by()`, `name()`, `saving()` |
| `meta galbraithplot` | Radial/Galbraith plot of standardized effect vs precision with regression line and CI band | `random()`/`fixed()`, `level()`, `name()`, `saving()` |
| `meta labbeplot` | L'Abbé plot for binary 2×2 arm event probabilities with line of no effect and pooled effect curve | `common()`/`random()`, `esize()`, `name()`, `saving()` |
| `estat bubbleplot` | Post-`meta regress` bubble plot with inverse-variance scaled markers, fitted line, and CI band | `noci`, `recast()`, `name()`, `saving()` |

## Detailed semantics

- All five plot commands produce valid standalone `<svg>` documents with explicit axes, legends, study markers, and model subtitles.
- Graph export respects `saving(filename[, replace])` (returning `r(602)` if file exists without `replace`) and `name(graphname)` in-memory storage.

## Verification test cases

- [test-007-metaforestplot.R](../../tests/r/manual-meta/test-007-metaforestplot.R)
- [test-009-metagalbraithplot.R](../../tests/r/manual-meta/test-009-metagalbraithplot.R)
- [test-010-metalabbeplot.R](../../tests/r/manual-meta/test-010-metalabbeplot.R)
- [test-013-estatbubbleplot.R](../../tests/r/manual-meta/test-013-estatbubbleplot.R)
- [test-014-metafunnelplot.R](../../tests/r/manual-meta/test-014-metafunnelplot.R)
