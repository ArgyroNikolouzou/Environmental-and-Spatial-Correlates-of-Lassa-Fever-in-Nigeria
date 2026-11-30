"""
nigeria_state_adjacency.py

First-order "queen contiguity" adjacency list for Nigeria's 36 states plus the
Federal Capital Territory (FCT), used as the spatial weights structure for the
Global Moran's I / Getis-Ord Gi* analysis in 04_spatial_autocorrelation.py.

This adjacency was compiled manually from standard Nigerian state boundary
geography (i.e., which states physically share a border), since a full
polygon shapefile with topology was not bundled with this data release.
It is intended as a lightweight, transparent substitute for a GIS-derived
contiguity matrix (e.g., from the HDX Nigeria administrative boundary
shapefile) and should be replaced with a shapefile-derived weights matrix
(e.g., via `libpysal.weights.Queen.from_shapefile`) if higher positional
accuracy is required.

Run this file directly to check that the adjacency list is symmetric
(i.e., if A lists B as a neighbour, B also lists A).
"""

adjacency = {
    "Abia": ["Imo", "Rivers", "Akwa Ibom", "Anambra", "Ebonyi"],
    "Adamawa": ["Borno", "Gombe", "Taraba"],
    "Akwa Ibom": ["Abia", "Cross River", "Rivers"],
    "Anambra": ["Delta", "Imo", "Enugu", "Kogi", "Abia"],
    "Bauchi": ["Kano", "Jigawa", "Yobe", "Gombe", "Taraba", "Plateau", "Kaduna"],
    "Bayelsa": ["Delta", "Rivers"],
    "Benue": ["Nasarawa", "Taraba", "Cross River", "Enugu", "Kogi", "Ebonyi"],
    "Borno": ["Yobe", "Adamawa", "Gombe"],
    "Cross River": ["Benue", "Ebonyi", "Akwa Ibom"],
    "Delta": ["Edo", "Anambra", "Imo", "Bayelsa", "Rivers", "Ondo"],
    "Ebonyi": ["Enugu", "Benue", "Cross River", "Abia"],
    "Edo": ["Delta", "Kogi", "Ondo"],
    "Ekiti": ["Kwara", "Kogi", "Ondo", "Osun"],
    "Enugu": ["Anambra", "Kogi", "Benue", "Ebonyi", "Imo"],
    "Gombe": ["Bauchi", "Yobe", "Borno", "Adamawa", "Taraba"],
    "Imo": ["Abia", "Anambra", "Rivers", "Delta", "Enugu"],
    "Jigawa": ["Kano", "Bauchi", "Yobe", "Katsina"],
    "Kaduna": ["Zamfara", "Katsina", "Kano", "Bauchi", "Plateau", "Nasarawa", "Niger", "Kebbi"],
    "Kano": ["Katsina", "Jigawa", "Bauchi", "Kaduna"],
    "Katsina": ["Zamfara", "Kaduna", "Kano", "Jigawa"],
    "Kebbi": ["Sokoto", "Zamfara", "Niger", "Kaduna"],
    "Kogi": ["Niger", "Kwara", "Ekiti", "Ondo", "Edo", "Anambra", "Enugu", "Benue", "Nasarawa", "FCT"],
    "Kwara": ["Niger", "Kogi", "Ekiti", "Osun", "Oyo"],
    "Lagos": ["Ogun"],
    "Nasarawa": ["FCT", "Kaduna", "Plateau", "Benue", "Kogi", "Taraba"],
    "Niger": ["Kebbi", "Zamfara", "Kaduna", "FCT", "Kogi", "Kwara"],
    "Ogun": ["Lagos", "Oyo", "Osun", "Ondo"],
    "Ondo": ["Ekiti", "Kogi", "Edo", "Delta", "Osun", "Ogun"],
    "Osun": ["Kwara", "Ekiti", "Ondo", "Ogun", "Oyo"],
    "Oyo": ["Kwara", "Osun", "Ogun"],
    "Plateau": ["Bauchi", "Kaduna", "Nasarawa", "Taraba"],
    "Rivers": ["Bayelsa", "Imo", "Abia", "Akwa Ibom", "Delta"],
    "Sokoto": ["Zamfara", "Kebbi"],
    "Taraba": ["Adamawa", "Gombe", "Bauchi", "Plateau", "Nasarawa", "Benue"],
    "Yobe": ["Borno", "Gombe", "Bauchi", "Jigawa"],
    "Zamfara": ["Sokoto", "Kebbi", "Niger", "Kaduna", "Katsina"],
    "FCT": ["Niger", "Nasarawa", "Kogi"],
}


# Corrections identified by an independent re-compilation of the list
# (Section 2.7 of the manuscript): three borders missing from the list above
# and two pairs that do not share a boundary.
EDGES_ADD = [("Abia", "Enugu"), ("Abia", "Cross River"), ("FCT", "Kaduna")]
EDGES_REMOVE = [("Enugu", "Imo"), ("Kaduna", "Kebbi")]


def corrected_adjacency(adj: dict = None) -> dict:
    """Return a copy of the adjacency list with the five corrections applied."""
    adj = {k: list(v) for k, v in (adj or adjacency).items()}
    for a, b in EDGES_ADD:
        if b not in adj[a]:
            adj[a].append(b)
            adj[b].append(a)
    for a, b in EDGES_REMOVE:
        if b in adj[a]:
            adj[a].remove(b)
            adj[b].remove(a)
    return adj


def n_edges(adj: dict) -> int:
    return sum(len(v) for v in adj.values()) // 2


def check_symmetry(adj: dict) -> list[tuple[str, str]]:
    """Return a list of (state, neighbour) pairs where the adjacency is not
    listed symmetrically in both directions."""
    problems = []
    for state, neighbours in adj.items():
        for n in neighbours:
            if state not in adj.get(n, []):
                problems.append((state, n))
    return problems


if __name__ == "__main__":
    issues = check_symmetry(adjacency)
    if issues:
        print("Asymmetric adjacency entries found:")
        for a, b in issues:
            print(f"  {a} -> {b} (but {b} does not list {a})")
    else:
        print(f"OK: adjacency list is symmetric for all {len(adjacency)} states/FCT.")
    for name, a in (("original", adjacency), ("corrected", corrected_adjacency())):
        print(f"{name}: {n_edges(a)} edges, mean {2 * n_edges(a) / len(a):.2f} neighbours, "
              f"symmetric = {not check_symmetry(a)}")
