"""Pearson correlation and Louvain clustering of membrane-protein phosphosites."""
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
import matplotlib as mpl   # <-- move this up before using mpl.rcParams

# Recommended settings for vector outputs
mpl.rcParams['pdf.fonttype'] = 42      # embed TrueType fonts in PDF
mpl.rcParams['ps.fonttype']  = 42
mpl.rcParams['svg.fonttype'] = 'none'  # keep text as text in SVG
mpl.rcParams['savefig.bbox'] = 'tight'
mpl.rcParams['savefig.transparent'] = True
# ------------------------

# Load and preprocess your data
parser = argparse.ArgumentParser(description="correlation network")
parser.add_argument("input", type=Path, help="Prepared site x phospho score TSV; see data/README.md")
parser.add_argument("--threshold", type=float, default=0.80, help="Pearson r threshold (default: 0.80, as in the article)")
parser.add_argument("--out", type=Path, required=True)
parser.add_argument("--exclude-zero", action="store_true", default=True, help="Exclude all-zero sites (default)")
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

# Normalize the correlation values
scaler = MinMaxScaler()
normalized_correlations = scaler.fit_transform(correlation_matrix)

# Create nodes
for i, protein in enumerate(correlation_matrix.columns):
    G.add_node(protein, pos=(normalized_correlations[i][0], 0))

# Threshold for high correlation
threshold = args.threshold
for i in range(len(correlation_matrix.columns)):
    for j in range(i + 1, len(correlation_matrix.columns)):
        if correlation_matrix.iloc[i, j] >= threshold:
            G.add_edge(correlation_matrix.columns[i], correlation_matrix.columns[j])

# Louvain community detection
partition = community.best_partition(G, random_state=args.seed)

# Assign community colors
community_colors = {}
for node, community_id in partition.items():
    if community_id not in community_colors:
        color = plt.cm.Paired(community_id / len(set(partition.values())))
        community_colors[community_id] = color
    G.nodes[node]['color'] = community_colors[community_id]

# Identify representative nodes per cluster
cluster_labels = {}
for community_id in set(partition.values()):
    cluster_nodes = [node for node, comm_id in partition.items() if comm_id == community_id]
    subgraph = G.subgraph(cluster_nodes)
    degree_centrality = nx.degree_centrality(subgraph)
    most_interactive_node = max(degree_centrality, key=degree_centrality.get)
    cluster_labels[most_interactive_node] = f'Cluster {community_id} ({most_interactive_node})'

# Node positions
pos = nx.spring_layout(G, seed=42)

# Shift labels (optional utility)
def shift_labels_to_right(pos, shift):
    shifted_pos = {}
    for node, (x, y) in pos.items():
        shifted_pos[node] = (x + shift, y)
    return shifted_pos

shifted_pos = shift_labels_to_right(pos, shift=0.05)

# Draw the full network
plt.figure(figsize=(12, 12))
node_colors = [G.nodes[node]['color'] for node in G.nodes]
edge_colors = [(0.5, 0.5, 0.5, 0.0)] * len(G.edges)

nx.draw(
    G,
    pos,
    with_labels=False,
    node_size=100,
    node_color=node_colors,
    edge_color=edge_colors,
)

# Legend
legend_elements = [
    Line2D([0], [0], marker='o', color=community_colors[cluster_id],
           label=f'Cluster {cluster_id}',
           markerfacecolor=community_colors[cluster_id], markersize=10)
    for cluster_id in set(partition.values())
]
plt.legend(handles=legend_elements, title="Clusters", loc='right', prop={'size': 14})

# Highlight ALK nodes
filtered_nodes = [node for node in G.nodes if "ALK_" in node]
labels = {node: node for node in filtered_nodes}
node_size = [500 if "ALK_" in node else 100 for node in G.nodes]
node_border_color = ['Black' if "ALK_" in node else 'none' for node in G.nodes]

nx.draw_networkx_nodes(G, pos, node_size=node_size, node_color=node_colors,
                       edgecolors=node_border_color, linewidths=1.5)
nx.draw_networkx_labels(G, pos, labels, font_size=12, font_color='black')

# ---- SAVE FULL NETWORK AS VECTOR ----
plt.savefig(args.out / 'Full_Network.svg', format='svg')
plt.savefig(args.out / 'Full_Network.pdf', format='pdf')
plt.close()

# Cluster-specific figures
for cluster_id in set(partition.values()):
    cluster_nodes = [node for node, comm_id in partition.items() if comm_id == cluster_id]
    cluster_graph = G.subgraph(cluster_nodes)

    filtered_nodes = [node for node in cluster_graph.nodes if "_Y" in node]

    plt.figure(figsize=(36, 36))
    node_colors = [G.nodes[node]['color'] for node in filtered_nodes]
    edge_colors = [(0.5, 0.5, 0.5, 0.1)] * len(cluster_graph.edges)

    nx.draw(
        cluster_graph,
        pos,
        with_labels=False,
        nodelist=filtered_nodes,
        node_size=750,
        node_color=node_colors,
        edge_color=edge_colors,
    )

    labels = {node: node for node in filtered_nodes}
    nx.draw_networkx_labels(cluster_graph, pos, labels, font_size=32, font_color='black')

    plt.title(f'Cluster {cluster_id} Network')

    # ---- SAVE CLUSTER NETWORK AS VECTOR ----
    plt.savefig(args.out / f'Cluster_{cluster_id}_Network.svg', format='svg')
    plt.savefig(args.out / f'Cluster_{cluster_id}_Network.pdf', format='pdf')
    plt.close()

# Save cluster protein lists
cluster_protein_lists = {cluster_id: [] for cluster_id in set(partition.values())}
for node, community_id in partition.items():
    cluster_protein_lists[community_id].append(node)

cluster_dataframes = {cluster_id: pd.DataFrame({'Protein Names': protein_list})
                      for cluster_id, protein_list in cluster_protein_lists.items()}

for cluster_id, dataframe in cluster_dataframes.items():
    filename = args.out / f'Cluster_{cluster_id}_Proteins.csv'
    dataframe.to_csv(filename, index=False)
    print(f'Data for Cluster {cluster_id} saved to {filename}')
# Additional machine-readable output (does not alter clustering).
pd.DataFrame(list(partition.items()), columns=["site_id", "community"]).to_csv(args.out / "communities.tsv", sep="\t", index=False)
pd.DataFrame([(a,b,correlation_matrix.loc[a,b]) for a,b in G.edges], columns=["site_a","site_b","pearson_r"]).to_csv(args.out / "edges.tsv", sep="\t", index=False)

