# Generate the `igraph` for a Network Adjacency Matrix

Given the adjacency matrix of an undirected graph, returns the
corresponding
[`igraph`](https://r.igraph.org/reference/aaa-igraph-package.html)
containing the list of nodes and edges.

`generateNetworkFromAdjacencyMat()` is a deprecated equivalent of
`generateNetworkGraph()`.

## Usage

``` r
generateNetworkGraph(
  adjacency_matrix
)

# Deprecated equivalent:
generateNetworkFromAdjacencyMat(
  adjacency_matrix
)
```

## Arguments

- adjacency_matrix:

  A symmetric matrix. Passed to
  [`graph_from_adjacency_matrix()`](https://r.igraph.org/reference/graph_from_adjacency_matrix.html).

## Value

An object of class
[`igraph`](https://r.igraph.org/reference/aaa-igraph-package.html),
containing the list of nodes and edges corresponding to
`adjacency_matrix`.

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
toy_data <- simulateToyData(sample_size = 10)

adj_mat <-
  generateAdjacencyMatrix(
    toy_data$CloneSeq
  )

igraph <-
  generateNetworkGraph(
    adj_mat
  )
```
