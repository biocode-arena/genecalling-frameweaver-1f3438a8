# FrameWeaver 1.0.0

FrameWeaver predicts protein-coding genes in prokaryotic and viral DNA. It is an ab initio, self-training
method: every parameter that describes the input is re-estimated from the input itself, starting from weak
priors that were fitted on the supplied development items. It is written in C++17 with no dependencies.

## Algorithm

FrameWeaver treats a contig as a chain of genes separated by signed distances (a generalised hidden Markov
model whose states are whole genes) and computes the posterior probability of every candidate gene.

### Gene score

Each open reading frame (ORF) with each candidate start (`ATG`, `GTG`, `TTG`, or the contig edge) receives a
log-odds score against non-coding sequence. The score is the sum of:

- **Coding potential.** A three-periodic fifth-order Markov chain against a homogeneous, strand-symmetric
  fifth-order background. Each order is shrunk towards the next shorter one. The log-odds is multiplied by 0.8
  because neighbouring codons are not independent.
- **Generic coding potential.** An alternative for genes whose composition differs from the rest of the genome.
  It compares prior codon usage at the G+C content of the ORF with plain base composition at the same G+C. It
  carries a penalty of 7 nats, and an ORF uses it only when it beats the native model.
- **Translation start.** Start codon usage, base composition at 40 positions before and 12 after the start
  codon, and a mixture of "no motif", a ribosome-binding motif and one unconstrained motif. Both motifs have
  width 6 and a learned spacing. The first starts from the 16S rRNA complement `AGGAGG`; the second starts from
  the most over-represented 6-mer and is only sought with more than 200 training starts.
- **Gene length.** A log-normal law, adapted to the input, and stop codon usage. Genes of 40 codons or fewer lose
  2 nats; this penalty fades out at 60 codons.
- **Outermost start.** 0.3 nats are lost for each competitive start left upstream (at most five are counted).

Genes cut by a contig end use the survival function of the length law and need no start codon.

### Chain of genes

Forward-backward runs over all plausible ORF and start combinations. Transitions use the density of the signed
distance between neighbours, separately for the same strand, convergent and divergent pairs. Overlaps up to 250
bases are allowed, and evidence in the shared part is counted once. A gene is reported when the posterior summed
over its starts is at least 0.5; the start with the highest posterior is used. Chromosomes are decoded in fixed
400 kb blocks with 60 kb margins, so results do not depend on the thread count.

### Self-training

All models are re-estimated from the current posteriors for four rounds. Codons, background bases and start
contexts that took part in training are scored with **leave-one-out** estimates. Without this, a gene partly
vouches for itself, which matters most for short inputs.

The first round uses a codon prior that is log-linear in the G+C content of the input: one bias per codon and one
slope per codon position. Training is repeated from sharp and flattened versions of the prior. The fit with the
highest likelihood on a common background wins.

### Genetic code

The input (or a 300 kb sample) is fitted with TAA/TAG/TGA, TAA/TAG (tables 4 and 25) and TAA/TGA (tables 15 and
16) as stops. A reassignment is accepted if it raises the log-likelihood by at least 3 % and 15 nats, and if at
least 22 % of the genes contain the reassigned codon. GFF3 attributes name table 4 or 15 for either member of a pair.

### Mixed collections

Contigs are split recursively in two by third-order Markov composition. A split is kept if it gains more than
0.004 nats per base and both sides hold at least 50 kb. Each group gets its own genetic code and models.

## Workflow

Input: a FASTA file. Output: a GFF3 file with one `CDS` row per gene. Score is the posterior probability;
attributes give truncation, start type, genetic code and log-odds.

1. `build.sh` compiles `src/*.cpp` into `bin/frameweaver`; `run.sh <genome.fna> <out.gff3> <threads>` runs it.
2. `src/main.cpp` parses arguments and writes GFF3.
3. `src/genome.cpp` reads FASTA, splits contigs at runs of 20 or more unknown bases and packs both strands.
4. `src/cluster.cpp` groups the contigs of mixed collections.
5. `src/annotator.cpp` chooses the genetic code and prior, then runs the training rounds. In each round:
   `src/orfs.cpp` supplies ORFs and starts (enumerated once per code), `src/coding.cpp` builds the Markov tables,
   `src/site.cpp` scores and trains the start model, and `src/lattice.cpp` runs forward-backward.
6. `src/common.h` holds shared types and the model settings. They can be overridden for experiments with
   `--set name=value`; `-v` prints the training log and `--dump FILE` writes all candidates of an ungrouped input.

`src/dev_params.h` holds the priors: codon biases and slopes, start and stop codon usage, length law and
neighbour distance counts. `tools/fit_params.py <dev_dir> src/dev_params.h` generates it from the development items
only. No other data source was used for any numeric parameter.

## References

No code was taken from any other program. General background:

- Shine and Dalgarno (1974), the 3' end of 16S rRNA and ribosome binding sites. Source of the `AGGAGG` seed.
- Dempster, Laird and Rubin (1977), expectation maximisation.
- Muto and Osawa (1987), G+C content by codon position across bacteria. Motivates the form of the codon prior;
  its slopes were fitted here, not taken from the paper.
- Rabiner (1989), hidden Markov models and the forward-backward algorithm.
- Lukashin and Borodovsky (1998), GeneMark.hmm; Salzberg et al. (1998), interpolated Markov models for gene
  finding; Hyatt et al. (2010), Prodigal. Prior art for this class of method.

## Development results

All numbers use only the supplied items in `../dev/mini` and the supplied `score.py` (version 3.0.0).

### Supplied items

Each item was run with `run.sh ../dev/mini/<item>/genome.fna <out>/<item>/out.gff3 8` and scored with
`score.score_run(Path("../dev/mini"), Path("<out>"), Path("../dev/mini"), None)`. Times are wall-clock seconds
including genetic code selection: the median of three runs with 8 threads, and one run with 1 thread.

| item | exact F1 | stop F1 | precision | recall | start accuracy | 8 threads (s) | 1 thread (s) | peak MB |
|---|---|---|---|---|---|---|---|---|
| i01 | 0.9477 | 0.9835 | 0.9808 | 0.9862 | 0.9636 | 0.12 | 0.38 | 19 |
| i02 | 0.9297 | 0.9974 | 0.9983 | 0.9965 | 0.9322 | 0.12 | 0.38 | 19 |
| i03 | 0.9366 | 0.9842 | 0.9822 | 0.9861 | 0.9517 | 0.16 | 0.56 | 19 |
| i04 | 0.9245 | 0.9434 | 1.0000 | 0.8929 | 0.9800 | 0.05 | 0.15 | 17 |
| i05 | 0.8571 | 0.8571 | 1.0000 | 0.7500 | 1.0000 | 0.04 | 0.10 | 17 |
| mean | **0.9191** | **0.9531** | | | | | | |

The outputs with 1 and 8 threads were byte-identical. The supplied genomes i01 to i03 joined into one 1.9 Mb file
(for timing only) took 0.37 s with 8 threads and 1.31 s with 1 thread. None of these inputs is long enough to be
decoded in several blocks, so i01 to i03 were also run with 90 kb blocks: all calls were the same.

### Fragments of the supplied items

The supplied genomes were cut into smaller inputs and their truth was clipped accordingly. Genes that lost their
stop became `ignore`.

| input | exact F1 | stop F1 |
|---|---|---|
| i01 to i03 as contigs of 0.8-3 kb or 2-20 kb (6 collections) | 0.9399 | 0.9792 |
| single 40 kb pieces (18) | 0.9311 | 0.9844 |
| single 6 kb pieces (23) | 0.9316 | 0.9739 |
| pooled contigs of two or three genomes (3 collections) | 0.9388 | 0.9771 |
| the same pooled contigs without contig grouping | 0.7962 | 0.8454 |

### Are the priors overfitted?

`fit_params.py` was rerun five times, each time without one item, and only that item and its fragments were scored.

| input | exact F1, priors from all items | exact F1, item held out |
|---|---|---|
| supplied items | 0.9191 | 0.9170 |
| contig collections | 0.9399 | 0.9388 |
| 40 kb pieces | 0.9311 | 0.9300 |
| 6 kb pieces | 0.9316 | 0.9136 |

The scalar settings in `src/common.h` were chosen by hand from sweeps on these same data and were not held out.
Most sweeps moved the means by less than 0.005, which is a few genes.

### What the experiments showed

These comparisons were made during development, so their baselines differ slightly from the final tables above.

- **Rare starts.** `CTG`, `ATT`, `ATC` and `ATA` were removed as candidates. They cost more false starts than they
  recovered (i01 exact F1 0.9205 with them, 0.9407 without). True genes with these starts are therefore missed or
  get another start.
- **Flattened priors.** With a prior deliberately fitted on i01 and i02 alone (25-26 % G+C), i04 (48 % G+C) scored
  0.00 from the sharp prior and 0.93 stop F1 once flattened priors were also tried.
- **Leave-one-out scoring.** Exact F1 rose from 0.9254 to 0.9303 on 40 kb pieces and from 0.9226 to 0.9306 on
  6 kb pieces. It did not change the complete genomes beyond noise.
- **Genetic code.** On the supplied items, the 40 kb and the 6 kb pieces, all inputs from i03 (table 4) gained at
  least 10 %, and no wrong reassignment gained more than 0.8 %.
- **No benefit.** Averaging the posteriors of several model variants did not beat a single model and was dropped.
- **Speed.** Four training rounds scored the same as eight and are used. Code selection on a sample, with fewer
  refits, cut the time for the joined 1.9 Mb input from 4.7 s to 1.5 s with 1 thread.

## Limits

- **G+C content.** The development genomes have 25 to 32 % G+C and the two phages 45 to 48 %. Accuracy above 48 %
  G+C was not measured because no such data were supplied. The method relies there on an extrapolated prior and on
  self-training.
- **Large inputs.** Speed and memory above 1.9 Mb were not measured because no larger input was supplied.
- **Recoded TAG.** Detection of tables 15 and 16 was only checked for false alarms. No supplied item uses them.
- **Verified starts.** Accuracy on experimentally verified starts was not measured; no `starts.tsv` was supplied.
- **Comparison.** No other gene finder was run, so relative performance was not measured.
- **Nested genes.** A gene inside another gene is not reported. This explains the misses in i05 and some in i04.
- **Other signals.** Programmed frameshifts, selenocysteine, introns and pseudogenes are not modelled. RNA genes are
  not masked, and genes shorter than 90 bases are not reported unless a contig end cuts them.
- **Small groups.** In mixed collections, organisms with less than 50 kb of sequence share models and genetic code
  with the most similar group.
