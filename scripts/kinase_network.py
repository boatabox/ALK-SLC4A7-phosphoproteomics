"""Pearson correlation and Louvain clustering of kinase phosphosites."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import pandas as pd
import networkx as nx
import matplotlib.pyplot as plt
from sklearn.preprocessing import MinMaxScaler
import community
from matplotlib.lines import Line2D  # Import Line2D for custom legend

# Load and preprocess your data as in your previous code
parser = argparse.ArgumentParser(description="correlation network")
parser.add_argument("input", type=Path, help="Prepared site x phospho score TSV; see data/README.md")
parser.add_argument("--threshold", type=float, default=0.70, help="Pearson r threshold (default: 0.70, as in the article)")
parser.add_argument("--out", type=Path, required=True)
parser.add_argument("--exclude-zero", action="store_true", default=True, help="Exclude all-zero sites (default)")
parser.add_argument("--mtor-genes", type=Path, help="Optional pathway gene symbols, one per line")
parser.add_argument("--seed", type=int, default=None, help="Optional Louvain seed; original was unspecified")
parser.add_argument("--include-zero", dest="exclude_zero", action="store_false", help="Retain all-zero sites for alternative analysis")
args = parser.parse_args()
if not -1 <= args.threshold <= 1:
    raise ValueError("Threshold must be between -1 and 1")
args.out.mkdir(parents=True, exist_ok=True)
data = pd.read_csv(args.input, delimiter=r'	')
if data.iloc[:,0].isna().any() or data.iloc[:,0].duplicated().any():
    raise ValueError("Missing or duplicate site identifiers")
if args.exclude_zero:
    data = data.loc[data.iloc[:,1:].apply(pd.to_numeric, errors="raise").fillna(0).ne(0).any(axis=1)]
if data.empty:
    raise ValueError("No sites remain")
data_transposed = data.transpose()
data_transposed.columns = data_transposed.iloc[0]
data_transposed = data_transposed[1:]
data_transposed = data_transposed.apply(pd.to_numeric, errors="raise").fillna(0)
correlation_matrix = data_transposed.corr()

# Create a NetworkX graph
G = nx.Graph()

# Normalize the correlation values to be between 0 and 1
scaler = MinMaxScaler()
normalized_correlations = scaler.fit_transform(correlation_matrix)

# Create nodes and add them to the graph with normalized positions
for i, protein in enumerate(correlation_matrix.columns):
    G.add_node(protein, pos=(normalized_correlations[i][0], 0))  # X-coordinate based on normalized correlation

# Adjust this threshold to control the number of clusters
threshold = args.threshold

# Add edges based on the threshold for high correlation
for i in range(len(correlation_matrix.columns)):
    for j in range(i + 1, len(correlation_matrix.columns)):
        if correlation_matrix.iloc[i, j] >= threshold:
            G.add_edge(correlation_matrix.columns[i], correlation_matrix.columns[j])

# Detect communities using the Louvain algorithm
partition = community.best_partition(G, random_state=args.seed)

# Create a list of colors for nodes based on their community membership
community_colors = {}
for node, community_id in partition.items():
    if community_id not in community_colors:
        # Custom color scheme with transparency
        color = plt.cm.Paired(community_id / len(set(partition.values())), alpha=0.25)  # Adjust alpha here
        community_colors[community_id] = color
    G.nodes[node]['color'] = community_colors[community_id]

# Use a force-directed layout to position nodes in 2D space
pos = nx.spring_layout(G, seed=42)

# Draw the network with custom node positions, edge transparency, and labels on the right
plt.figure(figsize=(12, 12))
node_colors = [G.nodes[node]['color'] for node in G.nodes]

# Create a list of edge colors with transparency (e.g., RGBA format)
edge_colors = [(0.5, 0.5, 0.5, 0.0)] * len(G.edges)  # 0.01 alpha for 1% transparency

# Draw the nodes and edges with custom edge colors
nx.draw(
    G,
    pos,
    with_labels=False,  # Disable default node labels
    node_size=100,
    node_color=node_colors,
    edge_color=edge_colors,
)

# Draw nodes with specific styles for nodes with "ALK_" in the protein name
node_size = [500 if "ALK_" in node else 100 for node in G.nodes]
node_border_color = ['Black' if "ALK_" in node else 'none' for node in G.nodes]
nx.draw_networkx_nodes(G, pos, node_size=node_size, node_color=node_colors, edgecolors=node_border_color, linewidths=1.5)

# Display labels for nodes with "ALK_" in the protein name
filtered_nodes = [node for node in G.nodes if "ALK_" in node]
labels = {node: node for node in filtered_nodes}
nx.draw_networkx_labels(G, pos, labels, font_size=12, font_color='black')

# Create a custom legend for clusters with full labels and matching colors
legend_elements = [Line2D([0], [0], marker='o', color=community_colors[cluster_id], label=f'Cluster {cluster_id}', markerfacecolor=community_colors[cluster_id], markersize=10)
                   for cluster_id in set(partition.values())]

plt.legend(handles=legend_elements, title="Clusters", loc='right', prop={'size': 14})

# Save the plot to a file
plt.savefig(args.out / 'network_plot.png', bbox_inches='tight')
plt.close()

# Initialize a dictionary to store lists of protein names for each cluster
cluster_protein_lists = {cluster_id: [] for cluster_id in set(partition.values())}

# Populate the dictionary with protein names
for node, community_id in partition.items():
    cluster_protein_lists[community_id].append(node)

# Create a DataFrame for each cluster
cluster_dataframes = {cluster_id: pd.DataFrame({'Protein Names': protein_list}) for cluster_id, protein_list in cluster_protein_lists.items()}

# Save each cluster's DataFrame to a separate CSV file
for cluster_id, dataframe in cluster_dataframes.items():
    filename = args.out / f'Cluster_{cluster_id}_Proteins.csv'
    dataframe.to_csv(filename, index=False)
    print(f'Data for Cluster {cluster_id} saved to {filename}')

    # Create a correlation matrix for proteins in the cluster
    cluster_proteins = dataframe['Protein Names'].tolist()
    cluster_data = data_transposed[cluster_proteins]
    cluster_correlation_matrix = cluster_data.corr()

    # Save the correlation matrix to a CSV file
    correlation_filename = args.out / f'Cluster_{cluster_id}_Correlation_Matrix.csv'
    cluster_correlation_matrix.to_csv(correlation_filename)
    print(f'Correlation matrix for Cluster {cluster_id} saved to {correlation_filename}')

# Additional machine-readable output (does not alter clustering).
pd.DataFrame(list(partition.items()), columns=["site_id", "community"]).to_csv(args.out / "communities.tsv", sep="\t", index=False)
pd.DataFrame([(a,b,correlation_matrix.loc[a,b]) for a,b in G.edges], columns=["site_a","site_b","pearson_r"]).to_csv(args.out / "edges.tsv", sep="\t", index=False)


# Cluster-specific pY and mTOR pathway views (Fig. S3B/C).
mtor_gene_file = args.mtor_genes or Path(__file__).resolve().parents[1] / 'data' / 'kinase_mtor_labels.txt'
mtor_genes = {g.strip() for g in mtor_gene_file.read_text().splitlines() if g.strip()}
for cluster_id in sorted(set(partition.values())):
    cluster_graph = G.subgraph([node for node, cid in partition.items() if cid == cluster_id])
    for name, filtered_nodes in [('pY', [n for n in cluster_graph if '_Y' in n]),
                                 ('mTOR', [n for n in cluster_graph if n.split('_', 1)[0] in mtor_genes])]:
        if not filtered_nodes:
            continue
        fig, ax = plt.subplots(figsize=(12, 12))
        nx.draw_networkx_edges(cluster_graph, pos, edge_color='gray', alpha=.1, ax=ax)
        nx.draw_networkx_nodes(cluster_graph, pos, nodelist=filtered_nodes, node_color=[G.nodes[n]['color'] for n in filtered_nodes], node_size=100, ax=ax)
        nx.draw_networkx_labels(cluster_graph, pos, labels={n:n for n in filtered_nodes}, font_size=8, ax=ax)
        ax.set_title(f'Cluster {cluster_id}: {name}')
        ax.set_axis_off()
        fig.savefig(args.out / f'Cluster_{cluster_id}_{name}.svg', bbox_inches='tight')
        plt.close(fig)
