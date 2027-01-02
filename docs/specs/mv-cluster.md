# Command spec: Cluster Analysis

- **Manual references:**
  - `cluster linkage`: <https://www.stata.com/manuals/mvclusterlinkage.pdf>
  - `cluster kmeans and kmedians`: <https://www.stata.com/manuals/mvclusterkmeansandkmedians.pdf>
  - `clustermat`: <https://www.stata.com/manuals/mvclustermat.pdf>
  - `cluster stop`: <https://www.stata.com/manuals/mvclusterstop.pdf>
  - `cluster generate`: <https://www.stata.com/manuals/mvclustergenerate.pdf>
  - `cluster utility`: <https://www.stata.com/manuals/mvclusterutility.pdf>
  - `cluster notes`: <https://www.stata.com/manuals/mvclusternotes.pdf>
  - `cluster programming utilities`: <https://www.stata.com/manuals/mvclusterprogrammingutilities.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `r-class` (`cluster stop`, `clustermat stop`, `cluster query`, `cluster parsedistance`)

## Summary

| Dimension | Specification |
| --- | --- |
| Hierarchical linkage | `single`, `complete`, `average` (UPGMA), `waverage` (WPGMA: $\frac{1}{2}(d_{ik}+d_{jk})$), `centroid`, `median`, `ward` (checked before `wa`). Unified Lance–Williams engine shared by `cluster` and `clustermat`; `ward`, `centroid`, and `median` operate on squared dissimilarities internally and return square-rooted heights for `L2` (squared for `L2squared`). |
| Distance measures | `L2`, `L2squared`, `L1`, `Linf`, Minkowski `L(#)`, range-normalized `Gower`, `correlation`, `cosine`, `matching`, binary `Jaccard` (excluding `0==0`), `Dice`, `canberra`. |
| Partitioning | `kmeans` and `kmedians` with `k()`, `measure()`, `start(firstk\|lastk\|krandom(#))`, `iterate()`, `keepcen`, `generate()`, `name()`. |
| Grouping & stopping | `cluster generate` (`group()`, `groups()`, `cut()`) tracks merged node IDs $\ge N$. `cluster stop` and `clustermat stop` implement Caliński–Harabasz pseudo-F (`r(calinski_#)`) and Duda–Hart $J_e(2)/J_e(1)$ + pseudo-$T^2$ (`r(duda_#)`, `r(dudat2_#)`). |
| Utilities & plots | `list`, `dir`, `drop`/`delete`, `use`, `rename`, `renamevar`, `note`/`notes`, `set`, `query [<clname>]`, `parsedistance`, `measures`, and `dendrogram`/`tree` (headless SVG). |
