# Label Nodes in a Network Graph Plot

Functions for annotating a graph plot to add custom labels to the nodes.

## Usage

``` r
labelNodes(
  net,
  node_labels,
  plots = NULL,
  size = 5,
  color = "black"
)

addGraphLabels(
  plot,
  node_labels,
  size = 5,
  color = "black"
)
```

## Arguments

- net:

  A [`list`](https://rdrr.io/r/base/list.html) of network objects
  conforming to the output of
  [`buildRepSeqNetwork()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/buildRepSeqNetwork.md)
  or
  [`generateNetworkObjects()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/generateNetworkObjects.md).
  See details.

- plot:

  A [`ggraph`](https://ggraph.data-imaginist.com/reference/ggraph.html)
  object containing the network graph plot.

- node_labels:

  A vector containing the node labels, where each entry is the label for
  a single node. The length should match the number of nodes in the
  plot.

- plots:

  Specifies which plots in `net$plots` to annotate. Accepts a character
  vector of element names or a numeric vector of element position
  indices. The default `NULL` annotates all plots.

- size:

  The font size of the node labels. Passed to the `size` argument of
  [`geom_node_text()`](https://ggraph.data-imaginist.com/reference/geom_node_text.html).

- color:

  The color of the node labels. Passed to the `size` argument of
  [`geom_node_text()`](https://ggraph.data-imaginist.com/reference/geom_node_text.html).

## Details

The list `net` must contain the named elements `igraph` (of class
[`igraph`](https://r.igraph.org/reference/aaa-igraph-package.html)),
`adjacency_matrix` (a [`matrix`](https://rdrr.io/r/base/matrix.html) or
[`dgCMatrix`](https://rdrr.io/pkg/Matrix/man/dgCMatrix-class.html)
encoding edge connections), and `node_data` (a
[`data.frame`](https://rdrr.io/r/base/data.frame.html) containing node
metadata), all corresponding to the same network. The lists returned by
[`buildRepSeqNetwork()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/buildRepSeqNetwork.md)
and
[`generateNetworkObjects()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/generateNetworkObjects.md)
are examples of valid inputs for the `net` argument.

Labels are added using
[`geom_node_text()`](https://ggraph.data-imaginist.com/reference/geom_node_text.html).

## Value

`labelNodes()` returns a copy of `net` with the specified plots
annotated.

`addGraphLabels()` returns a
[`ggraph`](https://ggraph.data-imaginist.com/reference/ggraph.html)
object containing the original plot annotated with the node labels.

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
toy_data <-
  simulateToyData(
    samples = 1,
    sample_size = 10,
    prefix_length = 1
  )

# Generate network
network <-
  buildNet(
    toy_data,
    seq_col = "CloneSeq",
    plot_title = NULL,
    plot_subtitle = NULL
  )

# Label each node with its receptor sequence
network <- labelNodes(network, "CloneSeq", size = 3)

network$plots[[1]]

```
