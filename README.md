# varbor

Variant effect prediction on an annotation graph, built with
[genogrove](https://github.com/genogrove).

varbor answers one question: given a variant and a reference annotation, what
does the protein become? It reads the annotation into a
[pygenogrove](https://github.com/genogrove/pygenogrove) graph in which
transcripts are indexed by position and exons are shared between the
transcripts that use them. A variant is applied to the transcripts that carry
it — as a change to the transcript's exon structure, or later to its sequence —
and the resulting transcript is translated from the annotated coding start.
Each predicted protein carries a nonsense-mediated decay call made on the
changed exon structure, not on the reference one.

The graph is the reason for the design. Because exons are shared keys and every
edge is one annotated intron carrying the list of transcripts that use it, a
splicing event can be matched against the annotation structurally — by asking
which transcripts contain a given chain of exons — rather than by string
matching junction identifiers.

**Status:** early development. Releases are `0.x` and the API may change between
them. Alternative splicing is implemented; exitrons, gene fusions, and SNVs and
indels follow, in that order.

## Install

```bash
pip install git+https://github.com/genogrove/varbor
```

Python 3.10 or newer. The single dependency, `pygenogrove`, is pinned exactly:
it decides how the annotation graph is written and read, and its behaviour
changes between versions, so a new one is adopted only after it has been tested
against this library.

## Coordinates

**All positions are 0-based with both ends inclusive**, and exon lists are in
genomic order regardless of strand. This matches pygenogrove and differs from
GTF/GFF3 (1-based, both ends inclusive) and from BED (0-based, half-open).
The two readers convert on the way in — `graph.parse_gtf` from GTF, and
`splicing.read_events` from SplAdder's 1-based GFF3 — so `Event.isoforms` is
already converted. Nothing downstream converts again.

On the minus strand, genomic order is the reverse of transcript order: the
transcript's first exon is the last element of the list. Functions working in
transcript space reverse internally: `mrna`, `mrna_offset` and `nmd` take the
strand, while `protein`, `cds_end_offset` and `splicing.effect` take it from
`tx`. `graph.transcripts` is a genomic-space query that also takes a strand, but
it *filters* on it — a query with the wrong strand returns nothing rather than
everything.

## Quick start

```python
from varbor import graph, splicing
from varbor.translate import genome

grove = graph.build("gencode.v44.annotation.gtf.gz")   # once per annotation
fetch = genome("GRCh38.primary_assembly.genome.fa")    # indexed on first use

# the directory holding SplAdder's merge_graphs_*_C<confidence>.confirmed files
for event in splicing.read_events("spladder_out", confidence=3):
    # both isoforms, since which one is the source is not known yet
    lo = min(iso[0][0] for iso in event.isoforms)
    hi = max(iso[-1][1] for iso in event.isoforms)
    overlapping = list(graph.transcripts(grove, event.chrom, event.strand, lo, hi))

    pair, reason = splicing.source_and_target(
        event, [exons for _, exons in overlapping])
    if pair is None:
        continue                      # not applicable; `reason` says why
    source, target = pair

    for tx, tx_exons in overlapping:
        eff = splicing.effect(fetch, tx, tx_exons, source, target)
        if eff is None or eff.outcome != "mutated":
            continue
        print(tx["transcript_id"], tx["gene_name"],
              eff.var_start, eff.nmd.status)
```

Building the graph is the expensive step, so serialize it once and reuse it:

```python
import pygenogrove as pg

graph.build("gencode.v44.annotation.gtf.gz").serialize("annotation.gg")
grove = pg.Grove.deserialize("annotation.gg")
```

A `.gg` file written by an older varbor lacks fields a newer one expects.
**Translation refuses it** rather than guessing: `protein` checks the fields in
`translate.REQUIRED` and raises `ValueError: transcript <id> lacks <fields>: the
annotation graph was built by an older varbor; rebuild it`. Rebuild whenever
varbor's graph contents change — the CHANGELOG says when that happens.

The guard covers the five fields in `REQUIRED`. A field added to the graph and
read back later should join them, or a stale graph reaches that reader with the
field missing and raises `KeyError` instead of the rebuild message — which is
already what happens for `cds_start_nf`, stored in the payload but absent from
`REQUIRED` and currently read by nothing.

## The modules

Four modules, each with one job. `graph` and `splicing` are the entry points;
`translate` and `nmd` are called by `splicing` and are useful directly.

### `varbor.graph` — the annotation

Builds and queries the graph. Transcripts are indexed keys, one index per
chromosome, so an interval query returns the transcripts overlapping it. Exons
are *external* keys: they participate in the graph but are never returned by a
query. Each distinct exon coordinate is one key, shared by every transcript
using it.

| Function | Returns |
|---|---|
| `parse_gtf(path)` | `{transcript_id: record}`, exons sorted genomically |
| `build(gtf_path)` | a `pg.Grove` of transcripts and their shared exons |
| `transcripts(grove, chrom, strand, start, end)` | yields `(record, exons)` for each overlapping transcript |
| `exons(grove, tx_key)` | one transcript's exons, in genomic order |

A transcript **record** is the payload on the indexed key, and is what every
other function means by `tx`. `parse_gtf` returns the same fields **plus
`exons`**; `build` strips that one, since the graph holds the exons as its own
keys. The table below is the payload:

| Field | Meaning |
|---|---|
| `transcript_id`, `gene_id`, `gene_name` | identifiers |
| `chrom`, `strand`, `start`, `end` | locus, 0-based closed |
| `cds_start`, `cds_end` | first and last coding base **in transcript orientation** — so on the minus strand `cds_start` is the greater coordinate |
| `cds_frame` | the frame of the codon at `cds_start` |
| `start_complete` | the CDS begins at a full start codon: a `start_codon` row, or neither a `cds_start_NF` tag nor a nonzero frame |
| `stop_codon` | the annotation gives a stop codon after the CDS |
| `cds_start_nf` | the `cds_start_NF` tag is present |

`cds_start` is `None` for a noncoding transcript, and the three CDS fields are
`None` together.

`parse_gtf` refuses rather than guesses: a transcript id appearing twice (as
pseudoautosomal copies can), an exon whose transcript has no transcript line, or
a line missing a mandatory attribute. Gzipped input is fine and line order does
not matter.

`build` **silently skips a transcript with a transcript line but no exon rows**,
so it appears in `parse_gtf`'s dict and not in the graph.

### `varbor.splicing` — alternative splicing

SplAdder reports every event class as **two isoforms with explicit exon lists**,
which is what makes one rule enough for all of them.

| Function | Purpose |
|---|---|
| `read_events(dir, confidence)` | `Event`s of every class from the confirmed GFF3 and txt files |
| `source_and_target(event, tx_exons)` | which isoform the annotation carries |
| `effect(fetch, tx, tx_exons, source, target)` | the event's effect on one transcript |
| `carries` / `locate` / `apply` | the structural matching, if you need it directly |

**`Event`**: `event_id`, `cls`, `chrom`, `strand`, `gene_id`, `isoforms` (two
exon lists), `row` (the txt row, kept whole, for read support — **`None` when no
`.txt.gz` sits beside the GFF3**).

`read_events` **raises `FileNotFoundError`** when no file matches the directory
and confidence level, rather than returning an empty list: a wrong path must not
look like a sample with no splicing events.

**The one rule.** The *source* is the isoform some annotated transcript carries;
the *target* is the other one. A transcript carries the source when the source's
**inner** structure appears in it consecutively — inner exon boundaries matching
exactly, while the outer ends are only the limits of the event, so the
transcript's own outer exon ends are kept. Applying the event replaces that
stretch with the target's exons. This covers exon skipping, alternative 3′ and
5′ sites, intron retention in either direction, mutually exclusive exons and
multiple exon skipping, with no per-class branching.

Which isoform is the source is decided **against the annotation**, not from
SplAdder's `HasNovelJunction` flag, which is attached to the wrong isoform for
roughly half of the alternative 3′/5′ site events.

`source_and_target` returns `(None, reason)` when the event cannot be applied:

| `reason` | Meaning |
|---|---|
| `not two isoforms` | malformed event |
| `annotated` | both isoforms are annotated — a switch between annotated isoforms, whose peptides are self |
| `both novel` | neither isoform is annotated, so there is no reference to change from |
| `isoform limits differ` | the two isoforms do not span the same interval |

**`Effect`**, returned by `effect`, or `None` if the transcript does not carry
the source:

| Field | Meaning |
|---|---|
| `outcome` | see the table below |
| `frameshift` | the change in spliced length is not a multiple of three |
| `exons` | the transcript's exons after the event |
| `mrna` | the spliced mutant sequence |
| `cds_offset` | mRNA index of the CDS start — **translation begins at `cds_offset + tx["cds_frame"]`**, not at `cds_offset` |
| `wt_protein`, `mt_protein` | reference and mutant proteins |
| `var_start` | index of the first residue that differs |
| `nmd` | the decay call, an `NMD` (below) |

| `outcome` | When |
|---|---|
| `noncoding` | the transcript has no CDS; only `exons` is set |
| `cds start lost` | the changed exons no longer **hold the annotated CDS start position** |
| `unchanged` | the mutant protein equals the reference |
| `truncated wt` | the mutant is a strict prefix of the reference |
| `mutated` | the mutant diverges and continues |

Two of those are narrower than their names suggest.

`cds start lost` is about the start *position*, not the start codon: it is set
only when `mrna_offset` cannot find `tx["cds_start"]` in the changed exons. An
event that alters the second or third base of a split start codon while keeping
the first still translates — literally, since the initiator no longer matches —
and comes back `mutated`. This is not a start-codon disruption detector.

`unchanged` is `mt == wt` and nothing more; there is no test of whether the
changed exons overlap the CDS. A UTR-only event is the common case, but mutually
exclusive coding exons encoding the same residues are `unchanged` too.

`frameshift` and `nmd` are set only where the change reaches the protein; they
are `None` for a noncoding transcript, a lost start, or a change confined to a
UTR.

### `varbor.translate` — sequence and translation

Sequence comes from a `fetch(chrom, start, end)` callable returning the bases of
the 0-based closed interval. `genome(path)` builds one over an indexed FASTA,
creating the index if it is missing — so any source of sequence works, including
a dict in a test.

| Function | Purpose |
|---|---|
| `genome(path)` | a `fetch` over an indexed FASTA |
| `mrna(fetch, chrom, strand, exons)` | the spliced sequence, 5′→3′ in transcript orientation |
| `mrna_offset(strand, exons, pos)` | mRNA index of a genomic position, or `None` |
| `translate(seq, chrom)` | residues up to the first stop |
| `stop_codon(seq, start, chrom)` | mRNA index of the first in-frame stop, or `None` |
| `protein(fetch, tx, exons, …)` | `(protein, mRNA, CDS offset)`; the offset is the CDS start, so reading frame starts at `offset + tx["cds_frame"]` |
| `cds_end_offset(tx, exons)` | where translation must stop at the annotated CDS end |

Two behaviours worth knowing. A **full start codon reads as `M`** whatever its
sequence, unless an event changes it — `protein` takes the reference initiator
codon for that comparison. And the **mitochondrial genetic code** is used for
`chrM`, `chrMT` and `MT`, selected per call from the chromosome.

### `varbor.nmd` — nonsense-mediated decay

`nmd(strand, exons, stop)` judges a stop codon in mRNA space **on whatever exon
structure the transcript has after the variant**, so moved junctions move the
decision. A stop escapes decay when no exon junction lies far enough downstream
to leave an exon junction complex behind:

| Rule | Escape when the stop is |
|---|---|
| 1 | in a single-exon transcript |
| 2 | within 100 nt of the 5′ end of exon 1, where translation can re-initiate downstream |
| 3 | in the penultimate exon, within 50 nt of the last junction |
| 4 | in the last exon |

Otherwise it is a decay target.

**`NMD`**: `status`, `exon` (1-based, transcript order), `dist_ejc` (bases from
the stop to its exon's 3′ end), `escape` (which rule applied).

| `status` | Set by | Meaning |
|---|---|---|
| `decay` | `nmd` | a decay target |
| `escape` | `nmd` | escapes, by the rule in `escape` |
| `nonstop` | `nmd` | the reading frame meets no stop codon — a different surveillance pathway, reported rather than judged by these rules |
| `unknown` | `effect` | the protein ends at an annotated CDS end that has no stop codon, so the stop is not known and neither is the call |

`exon`, `dist_ejc` and `escape` are all `None` for `nonstop` and `unknown`.

`unknown` is the module constant `nmd.UNKNOWN`, assigned by `splicing.effect`;
`nmd()` itself never returns it. **`nmd()` also returns a bare `None`** when no
exon holds the given `stop` index — not an `NMD` — so a direct caller must check
for that before reading `.status`. Through `effect` it cannot happen, because
the stop comes from the same spliced sequence as the exons.

Consumers of `Effect.nmd` must handle all four statuses: treating anything that
is not `decay` as escaping will mislabel `nonstop` and `unknown`.

## Tests

```bash
pip install -e '.[test]'
pytest tests/ -q
```

## License

GPL-3.0, see [LICENSE](LICENSE).
