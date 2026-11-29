# Compute Node-Level Network Properties

![\[Deprecated\]](figures/lifecycle-deprecated.svg)

Given the node metadata and
[`igraph`](https://r.igraph.org/reference/aaa-igraph-package.html) for a
network, computes a specified set of network properties for the network
nodes. The node metadata is returned with each property added as a
variable.

This function was deprecated in favor of
[`addNodeStats()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/addNodeStats.md)
in NAIR 1.0.1. The new function accepts and returns the entire list of
network objects returned by
[`buildRepSeqNetwork()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/buildRepSeqNetwork.md)
or by
[`generateNetworkObjects()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/generateNetworkObjects.md).
It can compute cluster membership and add the values to the node
metadata. It additionally updates the list element `details` with
further information linking the node-level and cluster-level metadata.

## Usage

``` r
addNodeNetworkStats(
  data,
  net,
  stats_to_include = chooseNodeStats(),
  cluster_fun = "fast_greedy",
  cluster_id_name = "cluster_id",
  overwrite = FALSE,
  verbose = FALSE,
  ...
)
```

## Arguments

- data:

  A data frame containing the node-level metadata for the network, with
  each row corresponding to a network node.

- net:

  The network
  [`igraph`](https://r.igraph.org/reference/aaa-igraph-package.html).

- stats_to_include:

  Specifies which network properties to compute. Accepts a vector
  created using
  [`chooseNodeStats()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/chooseNodeStats.md)
  or
  [`exclusiveNodeStats()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/chooseNodeStats.md),
  or the character string `"all"` to compute all network properties.

- cluster_fun:

  A character string specifying the clustering algorithm to use when
  computing cluster membership. Applicable only when
  `stats_to_include = "all"` or `stats_to_include["cluster_id"]` is
  `TRUE`. Passed to
  [`addClusterMembership()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/addClusterMembership.md).

- cluster_id_name:

  A character string specifying the name of the cluster membership
  variable to be added to `data`. Applicable only when
  `stats_to_include = "all"` or `stats_to_include["cluster_id"]` is
  `TRUE`. Passed to
  [`addClusterMembership()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/addClusterMembership.md).

- overwrite:

  Logical. If `TRUE` and `data` contains a variable whose name matches
  the value of `cluster_id_name`, then its values will be overwritten
  with new cluster membership values (obtained using
  [`addClusterMembership()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/addClusterMembership.md)
  with the specified value of `cluster_fun`). Applicable only when
  `stats_to_include = "all"` or `stats_to_include["cluster_id"]` is
  `TRUE`.

- verbose:

  Logical. If `TRUE`, generates messages about the tasks performed and
  their progress, as well as relevant properties of intermediate
  outputs. Messages are sent to
  [`stderr()`](https://rdrr.io/r/base/showConnections.html).

- ...:

  Named optional arguments to the function specified by `cluster_fun`.

## Details

Node-level network properties are properties that pertain to each
individual node in the network graph.

Some are local properties, meaning that their value for a given node
depends only on a subset of the nodes in the network. One example is the
network degree of a given node, which represents the number of other
nodes that are directly joined to the given node by an edge connection.

Other properties are global properties, meaning that their value for a
given node depends on all of the nodes in the network. An example is the
authority score of a node, which is computed using the entire graph
adjacency matrix (if we denote this matrix by \\A\\, then the principal
eigenvector of \\A^T A\\ represents the authority scores of the network
nodes).

See
[`chooseNodeStats()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/chooseNodeStats.md)
for a list of the available node-level network properties.

## Value

A copy of `data` with with an additional column for each new network
property computed. See
[`chooseNodeStats()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/chooseNodeStats.md)
for the network property names, which are used as the column names,
except for the cluster membership variable, whose name is the value of
`cluster_id_name`.

## See also

[`addNodeStats()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/addNodeStats.md)
[`chooseNodeStats()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/chooseNodeStats.md)

## References

Hai Yang, Jason Cham, Brian Neal, Zenghua Fan, Tao He and Li Zhang.
(2023). NAIR: Network Analysis of Immune Repertoire. *Frontiers in
Immunology*, vol. 14. [doi:
10.3389/fimmu.2023.1181825](https://www.frontiersin.org/articles/10.3389/fimmu.2023.1181825/full)

[Webpage for the NAIR
package](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/index.html)

## Author

Brian Neal (<Brian.Neal@ucsf.edu>)

## Examples

``` r
set.seed(42)
toy_data <- simulateToyData()

net <-
  generateNetworkObjects(
    toy_data,
    "CloneSeq"
  )

net$node_data <-
  addNodeNetworkStats(
    net$node_data,
    net$igraph
  )
#> Warning: `addNodeNetworkStats()` was deprecated in NAIR 1.0.1.
#> ℹ Please use `addNodeStats()` instead.

```
