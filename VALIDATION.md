# Validation

All Python files passed syntax parsing. The synthetic smoke test passed for summed ALK and adaptor profiles, including numerical checks of the site-score sum, sum of within-protein population SDs, bounds, plotted reference value, and original column-to-axis mapping. It also passed for dot plots, network matrix preparation, mTOR gene filtering, residue-count pie charts, and chromosome-track preparation.

Volcano and network execution were skipped because `adjustText` and `python-louvain` were unavailable in the test environment. Both dependencies are listed in `requirements.txt`. The remote g:Profiler call was not tested.

The complete publication dataset was not used for these tests. The ALK calculation follows the final profile notebook cell; the article-time input labels are explicit, with the original column-to-axis mapping available separately. Exact numerical reproduction of Fig. 1B, the final adaptor shading calculation and site membership, exact panel site identities, and network cluster membership/layout have not been independently verified against Dataset S1. The final chromosomal figure was rendered in Galaxy; the original Galaxy settings are not included.
