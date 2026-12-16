---
layout: default
title: About
description: Who did this work, how it was done and checked, how the repository is organized, and how to cite it.
---

## Who

The project is directed by David I. Ketcheson (King Abdullah University of Science and Technology). He started it
after Marlon Moenius shared surprising new results with him. Most of the programs, proofs and notes were written by
AI agents: mainly Claude (Anthropic), with some proofs and constructions by ChatGPT (OpenAI). D. K. Zhang had many
strong results on this problem before the project started, and the programs here follow his way of evaluating the
order conditions. Ketcheson, Zhang and Moenius plan to publish their results together.

## How the work was done

The work was organized as a team of AI agents with one supervising agent, which assigned tasks, reviewed the
results and kept the record. Heavy computations (searches, Gröbner bases, exact certificates) ran on a workstation.

- **A numbered record.** Every result is an item of [`FINDINGS.md`]({{ site.blob }}FINDINGS.md), dated, with the
  files and the checks behind it. Later corrections are marked in the item.
- **Independent checks.** Most results were checked by a separate agent that had not done the work, usually with its
  own code or its own reading of the proof, and the main results twice.
- **Exact or numerical.** A numerical solution of the order conditions is not taken as a method. A method counts
  in the tables only with exact coefficients or a proof that an exact method exists; DIRK methods without such a
  proof are marked as numerical.
- **Not peer reviewed.** Not every result has been read by a person, and nothing here has been through peer review.

## The repository

[github.com/ketch/high-order-RK-AI]({{ site.repo }}) holds everything:

| folder | content |
|---|---|
| [`realization/`]({{ site.tree }}realization/) | most of the results: proofs, methods, and the independent checks in `realization/checks/` |
| [`search/`]({{ site.tree }}search/) | numerical searches; methods in `search/solutions/` |
| [`lean/`]({{ site.tree }}lean/) | Lean 4 proof that order \\(p \ge 9\\) needs at least \\(p+4\\) stages, and that 13 is the minimum at order 9 |
| [`analysis/`]({{ site.tree }}analysis/) | earlier analysis and certificates |
| [`figures/`]({{ site.tree }}figures/) | the figures of this site and the scripts that draw them |
| [`data/`]({{ site.tree }}data/) | published methods by other authors, with sources |
| [`cgpt/`]({{ site.tree }}cgpt/) | notes and scripts written by ChatGPT, kept for the record; not all were checked |

Summaries: [`stage_bounds.md`]({{ site.blob }}stage_bounds.md) (bounds at each order, with sources) and
[`FINDINGS.md`]({{ site.blob }}FINDINGS.md). The notes are a dated record of the work, so older files can be
superseded by later ones. Paths and machine names in the files were replaced by placeholders, so some scripts need
their paths adjusted.

## How to cite

Use the metadata in [`CITATION.cff`]({{ site.blob }}CITATION.cff) (GitHub's "Cite this repository" button turns it
into BibTeX or APA), for example

```bibtex
@software{ketcheson2026stages,
  author  = {Ketcheson, David I.},
  title   = {How many stages does a {Runge--Kutta} method of order $p$ need?
             {Lower} bounds, methods and proofs},
  year    = {2026},
  url     = {https://github.com/ketch/high-order-RK-AI},
  note    = {Commit <hash>, accessed <date>}
}
```

The repository changes as the work goes on, so give the commit you used, and cite a particular result by its
FINDINGS number. Results of others that are reproduced or checked here should be cited from their sources:
M. Moenius ([doi:10.5281/zenodo.24887326](https://doi.org/10.5281/zenodo.24887326) for the growth like
\\(p^{3/2}\\); [doi:10.5281/zenodo.23874041](https://doi.org/10.5281/zenodo.23874041) for the 13-stage method of
order 9), D. K. Zhang ([RKResearch](https://github.com/dzhang314/RKResearch),
[RungeKuttaToolKit.jl](https://github.com/dzhang314/RungeKuttaToolKit.jl)), S. Khashin (Canad. Appl. Math. Quart.
17(3), 2009) and M. Stepanov (ETNA 63, 2025, [doi:10.1553/etna_vol63s609](https://doi.org/10.1553/etna_vol63s609)).

## License

The work of this project is under the BSD 2-clause license
([`LICENSE`]({{ site.blob }}LICENSE)), except for the manuscripts in the repository, for which no license is given
yet. Material by others keeps its own license; see
[`THIRD_PARTY.md`]({{ site.blob }}THIRD_PARTY.md).
