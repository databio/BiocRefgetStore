# BiocRefgetStore

BiocRefgetStore is an R package that lets you use a RefgetStore as a reference genome in Bioconductor. It gives a RefgetStore the BSgenome interface, so you can call `getSeq()` on it the way you would on any BSgenome package. You connect to a store, local or remote, and get sequences by digest. You do not need to manage FASTA files.

## Where to look

- [Getting started](getting-started.md) walks you through installing the package and reading sequences from a remote store.
- [Refgenie to BSgenome](refgenie-bsgenome.md) shows you how to forge a BSgenome package from a refgenie genome.
- [Benchmark](benchmark.md) compares the speed of BiocRefgetStore with BSgenome and Biostrings.
- [Reference](reference.md) documents every exported function, method and class.
