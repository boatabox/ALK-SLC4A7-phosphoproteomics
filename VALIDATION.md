# Validation

All 12 Python files passed syntax parsing. The synthetic smoke test passed for ALK and adaptor profiles (including numerical checks of total ± site-level SD and mean ± SD), SVG/TSV output, dot plots, network matrix preparation, mTOR gene filtering, the published residue-count pie charts, and chromosome-track preparation.

Volcano and network execution were skipped because `adjustText` and `python-louvain` were unavailable in the test environment; installation was attempted but the packages were not available from its package index. Both dependencies are listed in `requirements.txt`. The remote g:Profiler call was not tested.

The complete publication dataset was not used for these tests. The combined profile visualization, site identifiers corresponding to displayed panel labels, exact adaptor and pathway membership, and cluster membership/layout have not been independently compared numerically with the final figures. Chromosome-track preparation is included and tested with synthetic inputs. The final figure was rendered in Galaxy using Circos; the original Galaxy job configuration has not been independently checked. This repository covers the NB1 phosphoproteomics analyses contributed by Joel Johansson.
