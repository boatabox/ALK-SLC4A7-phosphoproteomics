"""Functional enrichment using g:Profiler."""
from gprofiler import GProfiler

import argparse
from pathlib import Path
parser = argparse.ArgumentParser(description="exploratory g:Profiler call")
parser.add_argument("genes", type=Path, help="Gene symbols, one per line; sent to external g:Profiler service")
parser.add_argument("--out", type=Path, required=True)
args = parser.parse_args()
args.out.parent.mkdir(parents=True, exist_ok=True)
gene_list = [line.strip() for line in args.genes.read_text().splitlines() if line.strip()]
# Initialize the g:Profiler client
gp = GProfiler(return_dataframe=True)

# Perform GO enrichment analysis
result = gp.profile(organism="hsapiens", query=gene_list)

# The 'result' variable contains all the hits, including non-significant ones
# You can access and manipulate the data as needed
print(result)
# Export the results to a tab-separated (TSV) file
result.to_csv(args.out, sep='\t', index=False)
