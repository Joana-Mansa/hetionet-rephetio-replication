# Replicating the Hetionet drug-repurposing method

**Joana Owusu-Appiah**
D&A MedLabs internship, December 2026

## Why I did this

Before working on a proprietary biomedical knowledge graph, I wanted to take a
published knowledge-graph method all the way through on my own: load the graph,
understand its shape, implement the scoring method, and validate it honestly.

I chose Project Rephetio (Himmelstein et al., *Systematic integration of
biomedical knowledge prioritizes drugs for repurposing*, eLife 2017) because it
is well documented, the graph is public, and the method is conceptually simple
enough that any gap between my results and theirs would be my own doing rather
than a missing detail.

The code is at
[hetionet-rephetio-replication](https://github.com/Joana-Mansa/hetionet-rephetio-replication).
Every number below regenerates from a committed CSV or a committed Cypher query.

## The graph

I loaded Hetionet v1.0 into a local Neo4j Desktop instance: **47,031 nodes of 11
types and 2,250,197 relationships of 24 types**, integrated from 29 public
databases. I first stored every node under a single `:Entity` label with `kind`
as a property, and every relationship as `:RELATES_TO` with the metaedge code as
a property. That is not how Hetionet ships, but it lets one Cypher query serve
every metapath, with only the metaedge parameter changing.

I later remodelled it to a typed schema, one label per node type and one
relationship type per metaedge, because the GraphRAG work needed a schema a
language model could reason about. The migration is in
`src/remodel_to_typed.cypher` and it is lossless: all 24 metaedge counts are
unchanged, and the committed feature tables regenerate from the typed graph to
within floating-point epsilon, so every number in this report still holds.

That remodelling taught me something I had not expected, and it is the reason I
am writing it down rather than treating it as housekeeping. Dropping the
`metaedge` property did not break the old queries loudly. Neo4j treats an
unknown relationship type as a warning, not an error, so every query written
against the old schema kept running and returned zero rows. Code that silently
returns nothing is worse than code that crashes, and the defence is a check that
asserts the schema is what you think it is before you trust an empty result.
`python src/schema.py` is that check.

I also pushed a filtered 14-metaedge clinical subgraph (21,646 nodes, 234,512
edges) to Neo4j AuraDB, so the clinically relevant slice is reachable without a
local database.

What exploring it told me:

- **The graph is overwhelmingly about genes.** Genes are 20,945 of 47,031 nodes
  (44.5%), and metaedges touching a gene account for 2,095,091 of 2,250,197
  relationships (93.1%). The two largest single metaedges are gene-participates-
  biological-process (559,504) and anatomy-expresses-gene (526,407).
- **Clinical edges are rare.** There are only 755 compound-treats-disease edges,
  390 compound-palliates-disease, and 543 disease-resembles-disease. The thing I
  wanted to predict is roughly 0.03% of the graph.
- **The hubs are anatomical.** The ten highest-degree nodes are all Anatomy:
  testis (23,879 edges), brain (23,633), adrenal gland (23,125), blood (20,791).
  They are hubs because tissues express thousands of genes, not because they are
  biologically central to disease. Any path-based score has to discount them, or
  every prediction routes through "expressed in testis".
- **Only a small corner of the graph is actually treatable.** Of 1,552 compounds
  and 137 diseases, only **387 compounds and 77 diseases** carry any treatment
  edge at all. This number mattered later.

## The method

A degree-weighted path count (DWPC) scores a compound-disease pair along a
*metapath*, a typed route through the graph. I used six, all of length two:

| Metapath | Reads as |
| --- | --- |
| `CbGaD` | compound **b**inds gene, gene **a**ssociated with disease |
| `CbGdD` | compound binds gene, gene **d**ownregulated in disease |
| `CbGuD` | compound binds gene, gene **u**pregulated in disease |
| `CdGaD` | compound **d**ownregulates gene, gene associated with disease |
| `CrCtD` | compound **r**esembles a compound that **t**reats the disease |
| `CtDrD` | compound **t**reats a disease that **r**esembles this one |

The first four are mechanistic: they explain *how* a drug might act. The last two
are similarity-based: they say a drug looks like something that works, or already
works on something similar.

Each path contributes `1 / (product of its edge endpoints' degrees, each raised
to 0.4)`, so paths through hubs are damped. The exponent 0.4 is the value the
original study used. Crucially, the degree is scoped to the *metaedge being
traversed*, not the node's total degree. Getting that scoping right is what makes
the damping mean anything, and it is the part I was most careful about.

I excluded the focal treatment edge from traversal, so a pair could never be
scored using the very edge being predicted.

## Checking my own first result

My first run gave **AUROC 0.926** across five folds, cross-validated with whole
diseases held out. I was pleased with it, and then I went looking for reasons it
might be too good. I found two.

**1. Two of my features were reading the answer sheet.** I had held out whole
diseases so that no disease appeared in both training and test. But I computed
all six features once, on the full graph, before splitting. `CrCtD` asks "does
another compound treat this disease?", so for a held-out disease it was built
from exactly the treatment edges I was claiming to hide. The disease holdout
protected the model fit but not the feature construction.

Thinking it through, `CrCtD` cannot be repaired under a disease holdout: *every*
`CrCtD` path for a pair ends on a treatment edge into that same disease, so
hiding the disease removes the feature rather than correcting it. The honest move
is to drop it from the strict protocol, not to patch it. `CtDrD` is different: it
uses the compound's treatments of *other* diseases, so it survives if I mask the
held-out diseases out of it, which I did, per fold.

**2. My negatives were too easy.** I had sampled negative pairs uniformly from
all 1,552 compounds and all 137 diseases. But positives concentrate on
well-studied drugs and diseases, so a random negative was usually an obscure
compound with almost no edges. Between 79% and 97% of my feature values were
exactly zero. Part of what my classifier had learned was "this compound has edges
at all", which is not biology.

The fix was to draw negatives only from compounds and diseases that appear in at
least one treatment, which is the space where a prediction is even meaningful.
That pool is 387 compounds by 77 diseases = **29,799 pairs**, of which 755 are
treatments and **29,044 are negatives**.

I later found that the original paper restricts its training set to pairs with a
nonzero prior and reports exactly **755 positives and 29,044 negatives**. I had
arrived at the paper's own training universe from a different direction, which
was a reassuring sign that the reasoning was sound.

## Results

Final numbers use the full training universe: **all 29,799 pairs, 755 positives
and 29,044 negatives**, the same set the original study fits on. Validation is
five-fold with whole diseases held out, no treatment edge of a held-out disease
informing any feature.

| Strict disease holdout (final protocol) | AUROC | AUPRC | Baseline |
| --- | --- | --- | --- |
| Gene metapaths + masked `CtDrD` | **0.833** | 0.177 | 0.025 |
| Gene metapaths only (mechanism alone) | **0.728** | 0.114 | 0.025 |

| Pair-level CV, only the focal edge hidden (the paper's setting) | AUROC |
| --- | --- |
| All six metapaths | 0.893 |

Average precision is the number that matters for a shortlist. At the real
prevalence of treatments, about 1 pair in 40 is a treatment; ranked by this
model, about 1 in 6 is. That is a sevenfold lift, and mechanism alone gives
fourfold.

### How I got from 0.926 to 0.833

Each row changes exactly one thing from the row above, all under disease-grouped
cross-validation:

| | AUROC |
| --- | --- |
| 1. First pass: easy negatives, all six metapaths | 0.926 |
| 2. Negatives restricted to treated compounds and diseases | 0.892 |
| 3. `CrCtD` dropped (not available under a disease holdout) | 0.836 |
| 4. `CtDrD` masked per fold **(strict protocol)** | 0.832 |

About a third of what I lost came from easy negatives and nearly all the rest
from the single feature that was reading held-out labels. The per-fold masking of
`CtDrD` itself cost only 0.004. Moving from the 4,530-pair sample to the full
29,799-pair universe then changed almost nothing (0.832 to 0.833), which is what
should happen: AUROC does not depend on class balance, and it confirms the sample
was representative.

The mechanistic features move the same way for the same reason: gene metapaths
alone go from 0.790 with easy negatives to 0.735 with honest ones, and the
per-fold masking leaves them untouched, exactly as it should, since no gene
metapath traverses a treatment edge. That invariance is a useful check that the
masking is doing what I think it is and nothing more.

Coefficients on the full universe:

| Metapath | Coefficient |
| --- | --- |
| `CrCtD` | +0.594 |
| `CbGaD` | +0.571 |
| `CtDrD` | +0.475 |
| `CdGaD` | +0.109 |
| `CbGdD` | -0.053 |
| `CbGuD` | +0.008 |

## What I take from this

**The mechanistic signal is real, and it is modest.** Four gene-mediated
metapaths, with no access to drug or disease similarity and never having seen the
test disease treated, reach AUROC 0.728 and raise average precision from 0.025 to
0.114, a fourfold lift. That is genuine signal from graph structure alone. It is
also a long way from a usable prediction, which is the honest framing: four in
five of the top-ranked pairs would still be wrong.

**Only two of the four gene metapaths carry anything.** With honest negatives,
`CbGaD` (+0.571) and `CdGaD` (+0.109) keep positive weight, while `CbGuD` falls to
+0.008 and `CbGdD` goes slightly *negative*. The class means agree: `CbGdD`
averages 0.000642 for non-treatments against 0.000643 for treatments, which is no
difference at all. In my first run, with easy negatives, all six features looked
positive and useful. The differential-expression metapaths were mostly reflecting
which genes are well studied rather than which genes matter to the disease. I
would not have seen this without changing the negatives.

**Mechanism holds up better than it first appeared.** On the full universe
`CbGaD` (+0.571) is essentially level with `CrCtD` (+0.594), the similarity
feature that dominated my first run at +1.20. Once negatives are drawn from the
space where a prediction is meaningful, direct drug-gene-disease evidence stands
up to chemical similarity rather than being swamped by it.

**Degree damping is doing real work.** With anatomy nodes carrying more than
23,000 edges, an undamped path count would be a popularity contest. The
per-metaedge degree scoping is the detail that makes the score about structure
rather than fame, and it is the first thing I would check in any path-based
scoring on another graph.

**Validation design decides what a number means.** The same features and the same
model give 0.926 or 0.833 depending only on how the folds are drawn and when the
features are computed. The number is a property of the protocol as much as the
method, so quoting one without the other says very little.

**The right baseline is a degree prior, not chance.** AUROC 0.728 only means
something once you know what a model with no biology in it scores on the same
split. I measured that, and the answer depends entirely on the protocol: 0.851,
0.550 or exactly 0.500. The section below works through it, because it turned out
to be the single most informative thing I did.

## How this compares to the original

I want to be careful here, because the comparison is easy to get wrong, and I got
it wrong myself at first.

The paper's headline **AUROC of 97.4%** is not a held-out cross-validation score.
It is how well the model ranks the 755 known indications among all 209,168
compound-disease pairs, with those treatment edges present in the graph the model
was trained on. The paper does not report a cross-validated AUROC and does not
state whether it held out pairs, compounds or diseases.

More tellingly, the paper reports that its degree-based **prior alone achieves
AUROC 97.9%** on the same set, slightly *better* than the full model. Almost all
of that headline number is explained by how well connected a compound and a
disease are, before any mechanism is considered.

I measured the same prior in my own setting, because it is the right yardstick
for my 0.728. Defining it as (treatments the compound already has) times
(treatments the disease already has) over my 29,799 pairs:

| How the prior is scored | AUROC |
| --- | --- |
| Counting the focal edge in its own degrees | 0.851 |
| Focal edge removed from both degrees | 0.550 |
| Strict disease holdout, five folds grouped by disease | **0.500** |

The last row is exact, and it is structural rather than coincidental: a held-out
disease has no treatment edges left in any training fold, so its prior is zero
for every candidate compound and every pair ties. Part of the fall from 0.851 to
0.550 is an artifact worth naming, since the median compound treats exactly one
disease and leave-one-out zeroes the prior for 258 of the 755 positives outright.
Restricted to compounds with at least three treatments, where that cannot happen,
the prior falls from 0.791 to 0.722 instead. Smaller, but still a real leak.

Splitting the prior is more interesting than the total. With the focal edge
removed, **disease popularity alone still scores 0.731, while compound
promiscuity alone scores 0.499**, which is chance to three decimal places. "This
disease is well studied" predicts treatments. "This drug treats many things" does
not, once you stop counting the treatment you are trying to predict.

This is the comparison that gives my headline number its meaning. Gene metapaths
reach 0.728 in exactly the protocol where the degree prior is pinned at 0.500.
Whatever the gene-mediated paths are capturing, it is not a restatement of how
well studied the disease is, because under a disease holdout that information is
simply gone.

So 97.4% and my 0.833 are not measuring the same thing, and I should not claim to
have come close to the paper or to have fallen short of it. The paper asks "can
this model rank known treatments highly?". I asked "can this model recognise a
treatment for a disease whose treatments it has never seen?". The second question
is harder and, for repurposing, the more useful one.

Where I am genuinely smaller than the paper is scale: they enumerated 1,206
metapaths of length 2 to 4, found 709 significant against permuted graphs,
computed 142, and finished with a 31-feature model. I used six metapaths, all of
length 2. That is a difference of scale, not of design.
## Closing the gap: permutation testing and the full enumeration

Everything above describes my first pass. Reading the paper properly afterwards, I
found that the thing I had listed as my largest limitation was not a detail I had
skipped but the mechanism the original method is built on. The permuted hetnets are
not a robustness check bolted onto the end. They are how metapaths get chosen at
all. So I rebuilt the feature pipeline around them.

### What changed

I moved off my own Cypher and onto the authors' own libraries, `hetnetpy` and
`hetmatpy`, and downloaded all six published hetnets: the real one and the five
degree-preserving permutations generated by XSwap. Before trusting any of it I
checked the enumeration against the paper. Counting every Compound to Disease
metapath up to length 4 gives 1,208, and dropping the two of length 1 that are the
prediction target itself gives **1,206, which is the paper's number exactly**. The
DWPC values my code produces agree with my earlier Cypher to eight decimal places,
so the two implementations are computing the same quantity.

Four things are now done the way the paper does them rather than the way I guessed.

**Metapaths are selected by Δ AUROC, not by hand.** For every metapath I compute
the DWPC on the real graph and on each of the five permuted graphs, then take
Δ AUROC = AUROC(real) minus the mean AUROC across permutations, and test it at a
5% false discovery rate with Benjamini-Hochberg. A metapath earns its place only
by beating its own degree-preserving null.

**The prior is a real feature.** The paper estimates, for each compound-disease
pair, the probability that a treatment edge would exist by degree alone, by
permuting the bipartite treatment network. I ran 744,975 permutations and entered
the result logit-transformed and unpenalised, as they did.

**The transform is theirs.** Mean scaling followed by inverse hyperbolic sine,
`asinh(DWPC / mean DWPC)`, computed per metapath with the mean taken from training
rows only. My first pass used `log1p(DWPC * 1000)`.

**The model is an elastic net with one exempt feature.** scikit-learn cannot
exclude a single column from the penalty, so the fit runs through statsmodels with
an explicit per-feature penalty vector, zero for the prior and the intercept.
Hyperparameters are chosen by nested cross-validation, so the folds that report a
score never participate in choosing it.

### What I could not do

I computed metapaths of length 2 and 3, which is 134 of the 1,206. Length 4 needs
dense gene-by-gene matrices and asks for 3.27 GiB in a single allocation, which
this machine does not have. The paper computed 142 metapaths, so the count is
close, but theirs were selected from the whole enumeration and mine were not.
Length 4 is where the large majority of the 1,206 lives.

### The permuted graphs are not a formality

The single most useful thing the permutations told me is that **the right null is
not 0.5**. Across the 134 metapaths the mean permuted AUROC is **0.563**, and five
metapaths score above 0.6 on the real graph while gaining nothing at all over their
own null. Those are metapaths that look predictive and are measuring degree.

My original six did not come through unscathed:

| metapath | AUROC | permuted | Δ | selected |
|---|---|---|---|---|
| `CrCtD` | 0.749 | 0.529 | +0.220 | yes |
| `CbGaD` | 0.717 | 0.586 | +0.131 | yes |
| `CtDrD` | 0.692 | 0.562 | +0.130 | yes |
| `CdGaD` | 0.599 | 0.580 | +0.019 | yes |
| `CbGuD` | 0.517 | 0.508 | +0.008 | yes |
| **`CbGdD`** | 0.505 | 0.509 | **-0.003** | **no** |

`CbGdD` fails outright. It scores slightly *below* its own permuted null, which
means every point of its apparent performance was degree structure. That is an
independent confirmation of something the first pass had already noticed from a
different direction: `CbGdD` was the one feature that took a negative coefficient,
and its class means were identical to three significant figures. Two unrelated
checks agreeing on the same useless feature is the sort of thing that makes me
trust the procedure.

In total **52 of 134 metapaths are selected**, of which 17 traverse a treatment
edge and 35 do not. The strongest mechanism-only paths are `CbGaD` (+0.131),
`CbGaDrD` (+0.120), `CbGiGaD` (+0.078) and `CbGeAlD` (+0.078).

### Results

| protocol | model | AUROC | folds |
|---|---|---|---|
| pair-level | prior alone | 0.850 | 0.858 0.825 0.853 0.842 0.871 |
| pair-level | DWPC, all 52 selected | 0.942 | 0.958 0.935 0.940 0.928 0.950 |
| pair-level | **DWPC + prior** | **0.947** | 0.959 0.933 0.945 0.939 0.960 |
| disease-grouped | prior alone | 0.844 | 0.824 0.815 0.874 0.877 0.832 |
| disease-grouped | DWPC, 35 clean paths | 0.749 | 0.702 0.726 0.715 0.812 0.792 |
| disease-grouped | **DWPC (clean) + prior** | **0.880** | 0.840 0.880 0.900 0.901 0.880 |

Under the pair-level protocol, which is the one closest to the paper, the full
model reaches **0.947 against their 0.974**, using 134 candidate metapaths where
they used 1,206. That is now a difference I am willing to read as scale, because
the method underneath is the same.

### What the prior does to my earlier conclusion

The first pass ended on a clean story: a crude degree prior scores exactly 0.500
under a disease holdout, so the 0.728 from gene metapaths could not be degree in
disguise. The properly estimated prior scores **0.844 under that same disease
holdout**, and I had to understand why before I could believe anything else.

The answer is that the two priors encode different things. Mine was compound
treatment-degree times disease treatment-degree, and under a disease holdout the
disease side is unavailable, which pins it near chance. The XSwap prior is
estimated on the real degree sequence and AUROC is pooled across all held-out
pairs rather than computed within each disease. Pooling means that knowing a
disease has many treatments still helps, even when that disease was never seen in
training. This is the same effect the first pass measured from the other side when
it found that disease popularity alone scores 0.731 while compound promiscuity
scores 0.499.

So the honest reading of the strict protocol is not the 0.749 and not the 0.880 on
its own, but the distance between them. **The prior alone gets 0.844, and the 35
mechanism-only metapaths lift it to 0.880.** The gene-level biology is adding
something real on top of a strong degree baseline, and that increment, not the
headline, is the measurement.

It is worth saying plainly that the first pass overstated its case. The claim was
that gene metapaths beat a degree baseline pinned at chance. The baseline was
pinned at chance because the baseline was weak, not because degree carries no
information under a disease holdout. The direction of the finding survives. Its
size does not.

## A second strand: GraphRAG with a local model

Separately from the scoring work, I put a small local language model in front of
the same graph to see whether it could be queried in natural language:
`qwen2.5-coder:3b` through Ollama, running on my own GPU with no API key and no
data leaving the machine. The notebook is `notebooks/graphrag_ollama.ipynb`.

I tested two routes. In the first, I write the Cypher and the model only phrases
the rows. In the second, Text2Cypher, I give the model the schema and it writes
the query itself. Everything is at temperature 0 and repeated three times, and
correctness is scored against hand-written ground-truth row counts rather than
against my impression of the output.

**A length cap is a silent filter.** My fixed query retrieved ten compounds.
Asking for the answer in three sentences produced a fluent paragraph naming
three of them and silently dropping seven, identically in all three repeats.
Retrieval was perfect and the answer was 30% complete, and nothing in the output
tells those apart. Asking instead for a complete list recovered all ten. The
lesson is that retrieval accuracy and answer accuracy are different numbers, and
only the second one reaches the reader. Counting entities retrieved against
entities named is one line of code.

**A worked example beats an instruction, and the gap is total.** Getting a 3B
model to produce correct edge direction was the hardest part. I compared four
schema framings on six questions, three repeats each:

| What the schema said | Exactly right | Wrote undirected Cypher |
| --- | --- | --- |
| Arrows written into the schema | 12/18 | 0/18 |
| Relationship types, no direction | 9/18 | 0/18 |
| Types plus an explicit instruction to drop arrows | 9/18 | 0/18 |
| The same instruction plus two worked examples | **18/18** | **18/18** |

The instruction on its own did not help a little, it did nothing: identical to
omitting it, and it never once produced the syntax it demanded. Two examples
took the same schema to a perfect score.

The design decision underneath is the part I would reuse. Rather than teaching
the model to get direction right, I removed direction from the problem: every
Hetionet relationship type joins exactly one ordered pair of labels, so
`-[:TREATS]-` is unambiguous and an undirected match loses nothing. The schema
that is easiest to use correctly is also the one that throws away information
the model never needed. Making a question impossible to ask wrongly is cheaper
than making a model answer it rightly.

**An incomplete schema produces wrong answers, not errors.** My first schema
listed 18 of the 24 relationship types. Those six missing types carry 992,070 of
2,250,197 relationships, so 44% of the graph was unreachable, while the schema
still declared node labels that only those types could reach. Across six
questions needing them, the 18-type schema failed every one: it invented a
relationship type that does not exist, it substituted real types meaning
something else, and once it did something worse.

Asked which anatomies upregulate CD52, a lymphocyte surface marker, the complete
schema answers lymph node, blood, bone marrow and lung. The incomplete schema
had no such relationship available, so it built a two-hop path through Disease
instead and returned ureter, gonad, renal system and renal vein. Both are
well-formed Cypher against a real graph returning real anatomy names. One is
correct and the other is unrelated, and the output gives a reader no way to tell
which they are holding.

This is the finding I would carry into any knowledge-graph assistant. The risk
is not the questions that fail. It is the questions that succeed wrongly, which
look exactly like the ones that succeed.

**Where the two strands meet.** The fixed query I used for retrieval is the
`CbGaD` metapath written as a question: compound binds gene, gene associated
with disease. It is the strongest single gene metapath in the replication, at
AUROC 0.717 alone. As a GraphRAG retrieval it returns ten compounds in whatever
order the database supplies, with `LIMIT 10` choosing them. As a DWPC feature,
the same traversal is degree-weighted so a compound binding a promiscuous hub
counts for less than one binding a specific gene, and the ten returned are the
ten best. The same path, unranked and ranked. The system worth building does
both: retrieve by path, rank by DWPC, phrase the ranked result, and keep the
path as the explanation of the score.

## Limitations

On the GraphRAG side: one model at one size, six benchmark questions about one
disease and two genes, and row count against ground truth as a coarse proxy for
correctness. Enough to establish a 9/18 against 18/18 gap, not enough to put an
interval on it. The 7B model is pulled locally and the ablation runs against it
unchanged, which is the first thing to do next.

- **Length 4 is missing.** I computed 134 of the 1,206 enumerated metapaths. The
  remaining 1,072 are all of length 4 and need more memory than this machine has.
  Their absence is the main reason 0.947 is not 0.974.
- **Pooled AUROC flatters the disease holdout.** Scores are pooled across all
  held-out pairs, so knowing that a disease is well studied still helps even when
  that disease was never trained on. A per-disease AUROC, averaged over diseases,
  would answer the question I actually care about and would almost certainly be
  lower.
- **Negatives are unvalidated, not confirmed failures.** A pair with no treatment
  edge may be an untried combination rather than a known non-treatment.
- **The selection test is mine, not theirs.** The paper reports testing Δ AUROC at
  a 5% false discovery rate but does not state the test. I used a one-sided
  one-sample t-test of the real AUROC against the five permuted values, then
  Benjamini-Hochberg. With five permutations that is a weak test, and a different
  reasonable choice would select a somewhat different set.

## What I would do next

1. **Compute the length-4 metapaths** on a machine with more memory. This is the
   one remaining structural difference from the original, and it is now a
   hardware problem rather than a methods problem.
2. **Report per-disease AUROC averaged across diseases**, not pooled. The gap
   between the pooled 0.880 and whatever that number turns out to be is the
   honest measure of how much of the strict result is disease popularity.
3. **Report precision at a usable shortlist depth**, such as precision at the top
   20 per disease, since that is what a person actually acts on.

## Relevance to the work ahead

The loop here is the one I expect to repeat on a proprietary graph: pull a
subgraph, score paths between the entities of interest, and validate in a way
that respects how the result will be used. Three things carry over directly.

Degree damping is not optional on a graph with hubs. The holdout unit has to
match the question: holding out pairs answers a different question from holding
out diseases, and only one of them tells you about a disease you have not studied
yet. And features must be built inside the fold, because a feature computed on
the whole graph can quietly read the labels you think you have hidden, which is
exactly what happened to me here.

The habit I most want to carry over is the one that produced this report: getting
a good number, not trusting it, and going looking for the reason it might be
wrong.
