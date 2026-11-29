# Package index

## Main Function

- [`buildRepSeqNetwork()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/buildRepSeqNetwork.md)
  [`buildNet()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/buildRepSeqNetwork.md)
  : Network Analysis of Immune Repertoire

## Searching for Associated TCR/BCR Clusters

Given multiple samples of AIRR-Seq data, search for TCR/BCR clusters
associated with a binary variable of interest

- [`findAssociatedSeqs()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/findAssociatedSeqs.md)
  [`findAssociatedSeqs2()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/findAssociatedSeqs.md)
  : Identify TCR/BCR Sequences Associated With a Binary Variable
- [`findAssociatedClones()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/findAssociatedClones.md)
  : Identify TCR/BCR Clones in a Neighborhood Around Each Associated
  Sequence
- [`buildAssociatedClusterNetwork()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/buildAssociatedClusterNetwork.md)
  : Build Global Network of Associated TCR/BCR Clusters

## Searching for Public TCR/BCR Clusters

Search for public TCR/BCR clusters across multiple samples of AIRR-seq
data

- [`findPublicClusters()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/findPublicClusters.md)
  : Find Public Clusters Among RepSeq Samples
- [`buildPublicClusterNetwork()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/buildPublicClusterNetwork.md)
  : Build Global Network of Public TCR/BCR Clusters
- [`buildPublicClusterNetworkByRepresentative()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/buildPublicClusterNetworkByRepresentative.md)
  : Build Global Network of Public TCR/BCR Clusters Using Representative
  Clones

## Network Properties

Compute network properties and perform cluster analysis

- [`addNodeStats()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/addNodeStats.md)
  : Compute Node-Level Network Properties
- [`chooseNodeStats()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/chooseNodeStats.md)
  [`exclusiveNodeStats()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/chooseNodeStats.md)
  : Specify Node-level Network Properties to Compute
- [`addClusterMembership()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/addClusterMembership.md)
  : Partition a Network Graph Into Clusters
- [`addClusterStats()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/addClusterStats.md)
  : Compute Cluster-Level Network Properties
- [`getClusterStats()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/getClusterStats.md)
  : Compute Cluster-Level Network Properties

## Network Visualization

Generate or modify plots of a network graph

- [`addPlots()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/addPlots.md)
  [`generateNetworkGraphPlots()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/addPlots.md)
  : Generate Plots of a Network Graph
- [`labelClusters()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/addClusterLabels.md)
  [`addClusterLabels()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/addClusterLabels.md)
  : Label Clusters in a Network Graph Plot
- [`labelNodes()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/addGraphLabels.md)
  [`addGraphLabels()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/addGraphLabels.md)
  : Label Nodes in a Network Graph Plot
- [`extractLayout()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/extractLayout.md)
  : Get Coordinate Layout From Graph Plot

## Manual Generation of Network Components

- [`generateNetworkObjects()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/generateNetworkObjects.md)
  : Generate Basic Output for an Immune Repertoire Network

- [`generateNetworkGraph()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/generateNetworkGraph.md)
  [`generateNetworkFromAdjacencyMat()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/generateNetworkGraph.md)
  :

  Generate the `igraph` for a Network Adjacency Matrix

- [`generateAdjacencyMatrix()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/generateAdjacencyMatrix.md)
  [`sparseAdjacencyMatFromSeqs()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/generateAdjacencyMatrix.md)
  : Compute Graph Adjacency Matrix for Immune Repertoire Network

## Loading, Filtering and Saving Data

- [`loadDataFromFileList()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/combineSamples.md)
  [`combineSamples()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/combineSamples.md)
  : Load and Combine Data From Multiple Samples
- [`filterInputData()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/filterInputData.md)
  : Filter Data Rows and Subset Data Columns
- [`aggregateIdenticalClones()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/aggregateIdenticalClones.md)
  : Aggregate Counts/Frequencies for Clones With Identical Receptor
  Sequences
- [`getNeighborhood()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/getNeighborhood.md)
  : Identify Cells or Clones in a Neighborhood Around a Target Sequence
- [`saveNetwork()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/saveNetwork.md)
  : Save List of Network Objects
- [`saveNetworkPlots()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/saveNetworkPlots.md)
  : Write Plots to a PDF

## Distance Functions

Used to quantify similarity between receptor sequences

- [`hamDistBounded()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/hamDistBounded.md)
  : Bounded Computation of Hamming Distance
- [`levDistBounded()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/levDistBounded.md)
  : Bounded Computation of Levenshtein Distance

## Other Functions and Topics

- [`simulateToyData()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/simulateToyData.md)
  : Generate Toy AIRR-Seq Data
- [`NAIR`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/NAIR-package.md)
  [`NAIR-package`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/NAIR-package.md)
  : NAIR: Network Analysis of Immune Repertoire

## Deprecated Functions

- [`addNodeNetworkStats()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/addNodeNetworkStats.md)
  **\[deprecated\]** : Compute Node-Level Network Properties
- [`plotNetworkGraph()`](https://mlizhangx.github.io/Network-Analysis-for-Repertoire-Sequencing-/reference/plotNetworkGraph.md)
  **\[deprecated\]** : Plot the Graph of an Immune Repertoire Network
