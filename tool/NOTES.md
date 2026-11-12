# cautious 0.1.0

Tracks entered: `short` (Illumina paired-end). Long-read datasets are not
accepted.

The assembler is a self-contained canonical 55-mer de Bruijn graph. It reads
FASTQ/FASTQ.GZ directly, counts exact two-bit k-mers, removes singleton
observations, and constructs the graph from k-mers seen at least twice. Both
strands are represented by one canonical key. Maximal non-branching paths are
walked in the strand-aware graph; every path stops at an ambiguity or an end,
so repeat junctions are not guessed. Paths shorter than 500 bp are omitted
from the FASTA output. No GPU is used. The `threads` argument is accepted by
the entry point; this implementation is intentionally single-process and its
CPU work remains within the benchmark's pinned allocation.

The graph and all temporary state are held in memory during `run.sh`; no
reference sequence, reference-derived k-mer, or external assembler is used.

Development commands run:

```text
./assemble/build.sh
./assemble/run.sh /tmp/nbb-sandboxes/20260926T010211622295_assembly_codex_agent/dev/mini/manifest.tsv mini55e.fa 8
```
