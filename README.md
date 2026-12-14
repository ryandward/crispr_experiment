# Barcoder

Barcoder designs CRISPR interference guide libraries for bacterial genomes. You
give it an annotated assembly, and it returns every spacer next to your PAM,
with the evidence you need to decide whether to order each one: how many places
in the genome that spacer binds, which gene it lands in, and how far into that
gene it sits.

The architectural goal is that every row the program emits should be defensible
on its own. A guide is not useful because a regular expression matched; it is
useful because it was aligned back against the genome it came from, counted,
and placed in a gene. Each stage of the pipeline exists to attach one more piece
of that evidence to the row, and the output is a tab-separated file at every
stage so the work drops into an existing analysis without an export step.

![The Barcoder overview, showing a worked example and the pipeline](docs/img/overview.png)

The worked example on that screen is not a mockup. The guide is one Barcoder
designed from the assembly bundled in `sequences/`, and the variants below it
are scored when the screen opens, by the same function the command line tools
call.

The interface states what is loaded and what came back, and nothing else.
Explanation lives in tooltips and in this file rather than on screen, because a
caption under every field is read once and scanned past every day after.

## What the three stages do

Barcoder fetches an annotated assembly from NCBI, designs guides against it, and
then turns the guides you keep into a graded knockdown series. The stages are
sequential because each one consumes the previous one's output.

**Design guides** scans both strands of every replicon for spacers that sit next
to your PAM, aligns all of them back against the genome with Bowtie, and reports
each alignment with the gene it falls in. The filters then narrow hundreds of
thousands of candidates down to the handful per gene you will actually order.

![The Design guides screen, with search parameters and filters applied to a Zymomonas mobilis assembly](docs/img/design-guides.png)

Filtering runs against the full result set rather than the rows on screen. In
the run shown above, 249,861 candidate spacers from Zymomonas mobilis ZM4
reduce to 5,985 guides, which is three per gene across 2,000 genes, each one
binding a single site in the genome and sitting inside a single gene.

![The results table, showing spacers coloured by base and banded by gene](docs/img/design-guides-table.png)

Sequence is set in plain monospace and the rows band by gene, so a block of
guides for one locus reads as a block. Nothing in a results table is coloured,
because every row of perfect matches carries the same four bases in a different
order and colouring them marks nothing.

**Tune activity** takes those guides and substitutes a single base in each one.
A perfect-match CRISPRi guide gives one level of repression; a guide carrying
one mismatch gives less, by an amount the position and the identity of the
substitution predict. Asking for a spread of predicted activities turns one gene
into a dose series instead of a single on-or-off reagent.

![The Tune activity screen generating mismatch variants from designed guides](docs/img/tune-activity.png)

In the variant table every base a variant shares with its parent guide is
dimmed, which leaves the substituted one as the only dark glyph in the row. The
substitution and its predicted activity are reported beside it. Reading down the
column, that dark letter walks away from the PAM as the predicted activity
rises.

![The variants table, with the substituted base highlighted in each spacer](docs/img/tune-activity-table.png)

Reading down that table shows the effect the model encodes: a mismatch far from
the PAM barely changes the predicted activity, and one immediately beside the
PAM costs the most.

**Fetch genomes** downloads assemblies by accession and puts them in
`sequences/`. It also lists whatever is already in that directory, including
files you copied in yourself, because a genome Barcoder did not download is just
as usable.

![The Fetch genomes screen listing the bundled assembly](docs/img/fetch-genomes.png)

## Installing

Barcoder needs Bowtie, which is easiest to get from Bioconda. Install Miniforge
if you do not already have a conda distribution:

```bash
curl -L -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash Miniforge3-$(uname)-$(uname -m).sh
```

Then create the environment and start the desktop application:

```bash
git clone https://github.com/ryandward/crispr_experiment.git
cd crispr_experiment
mamba env create -f environment.yml -n crispr_experiment
mamba activate crispr_experiment
python crispr_experiment.py
```

The repository ships with the Zymomonas mobilis ZM4 assembly in
`sequences/GCA_003054575.1.gb`, so you can run the whole pipeline immediately
without downloading anything.

## Running it from the command line

Every tool in the desktop application is a wrapper around a script that works on
its own, reads from files or standard input, and writes tab-separated values to
standard output. Progress and diagnostics go to standard error, so redirecting
standard output to a file is always safe.

To design guides for S. pyogenes Cas9, which recognises NGG downstream of a
20 nt spacer:

```bash
python assets/find_guides.py \
    --genome-file sequences/GCA_003054575.1.gb \
    --pam NGG \
    --barcode-length 20 \
    --mismatches 3 \
    --pam-direction downstream \
    > guides.tsv
```

To design for Cas12a, which recognises TTTV upstream of a longer spacer:

```bash
python assets/find_guides.py \
    --genome-file sequences/GCA_003054575.1.gb \
    --pam TTTV \
    --barcode-length 24 \
    --mismatches 0 \
    --pam-direction upstream \
    > cas12a_guides.tsv
```

`--mismatches` sets how many mismatches Bowtie will tolerate when it looks for
other places a spacer could bind, which is what the `sites` column counts. It
does not loosen the search for candidate spacers. `--regulatory` extends each
gene upstream by the given number of bases, so a guide landing in a promoter is
attributed to the gene it regulates rather than being reported as intergenic.

`find_guides.py` calls `targets.py` to do the alignment and annotation.
`targets.py` also runs on its own when you already have spacers to place, and it
takes the spacer FASTA, the genome, the PAM and the mismatch tolerance as
positional arguments:

```bash
python assets/targets.py spacers.fasta sequences/GCA_003054575.1.gb NGG 3 \
    --pam-direction downstream > placed.tsv
```

`mismatch.py` reads guides on standard input and writes the same rows back with
their variants interleaved:

```bash
python assets/mismatch.py --parameters_file assets/mismatch_parameters.csv \
    --num_variants 20 < guides.tsv > variants.tsv
```

`assembly_finder.py` downloads assemblies. NCBI asks callers to identify
themselves with an email address, which is sent to NCBI and stored in
`config.ini` so you are not asked again:

```bash
python assets/assembly_finder.py GCA_003054575.1 --source GenBank --email you@institution.edu
```

## What comes out

Every guide-design run produces the same seventeen columns, sorted by replicon
and then by coordinate. One spacer appears on as many rows as it has alignments,
so a spacer binding three sites occupies three rows that share a `spacer` value
and differ in their coordinates.

| Column | What it holds |
| --- | --- |
| `spacer` | The guide sequence as you would order it, with the PAM excluded. |
| `locus_tag` | Locus tag of the gene this alignment falls in, or `None` when it is intergenic. |
| `gene` | Gene name, where the annotation carries one. |
| `feature_types` | Annotated feature types for the locus, such as `CDS`, `tRNA`, `rRNA`, `ncRNA` or `tmRNA`. |
| `chr` | The replicon the alignment is on. |
| `pam` | The PAM actually found beside this alignment in the genome. |
| `mismatches` | Mismatches between the spacer and this alignment. The intended site is `0`. |
| `target` | The genomic sequence the spacer aligned to. |
| `tar_start`, `tar_end` | Coordinates of the alignment on the replicon. |
| `offset` | Bases from the start of the gene to the alignment, counted in the direction the gene reads. |
| `overlap` | How many bases of the alignment fall inside the gene body. |
| `sp_dir`, `tar_dir` | Strand the spacer reads on, and strand the gene reads on, as `F` or `R`. |
| `sites` | Distinct genomic sites this spacer aligns to within the mismatch tolerance. |
| `genes` | Distinct genes this spacer touches. |
| `intergenic` | Alignments for this spacer that fall outside any gene. |

A guide worth ordering usually has `sites` equal to 1, `genes` equal to 1 and
`overlap` equal to the full spacer length, which is what the three checkboxes on
the Design guides page select.

`mismatch.py` adds two more columns. `change_description` records the
substitution in the form `G12A`, naming the base that was there, the one-based
position in the spacer, and the base now in its place. `y_pred` is the predicted
activity on a scale where the perfect match is 1 and a fully disruptive
substitution approaches 0.

## How it works

**Circular replicons are handled by extending them, not by special-casing
them.** `create_topological_fasta` appends the first 100,000 bases of every
circular record to its own end before alignment. A spacer that spans the origin
then aligns to a single contiguous stretch like any other, and the coordinates
are mapped back onto the real replicon afterwards. Genes annotated as
`CompoundLocation` because they themselves wrap the origin are stitched back
into one continuous interval in the locus map. Linear records are left alone,
and topology is read from the GenBank file rather than assumed.

**Degenerate PAMs become regular expressions.** `convert_degenerate_to_regex`
expands each IUPAC code into the character class it stands for, so `TTTV`
becomes `TTT[ACG]` and matches TTTA, TTTC and TTTG while excluding TTTT.

| Code | Bases | Code | Bases |
| --- | --- | --- | --- |
| `R` | A, G | `B` | C, G, T |
| `Y` | C, T | `D` | A, G, T |
| `S` | C, G | `H` | A, C, T |
| `W` | A, T | `V` | A, C, G |
| `K` | G, T | `N` | A, C, G, T |
| `M` | A, C | | |

**Off-target counts come from alignment, not from string comparison.** Every
candidate spacer is written to a FASTA, converted to a synthetic FASTQ, and
aligned against the genome with Bowtie at the mismatch tolerance you set. The
SAM output is parsed back into rows, each alignment is checked for a real PAM at
the right distance and orientation, and alignments that fail that check are
dropped. A spacer that aligns somewhere without a usable PAM is not a viable
off-target, and counting it as one would reject good guides.

**Gene assignment carries distance, not just membership.** The locus map holds
every annotated feature with its interval and strand. For each alignment, the
program records which gene contains it, how many bases of the alignment lie
inside the gene body, and how far into the gene the alignment starts, measured
in the direction the gene is read. That offset is what lets you ask for guides
in the first third of every gene, which matters for CRISPRi because repression
is strongest near the 5' end.

**Large result sets stream.** Alignments are processed in batches of 25,000.
Each batch is deduplicated against a bounded cache of recently seen coordinates,
annotated, and appended to a temporary file, so peak memory stays flat as the
result set grows. The finished file is then ordered by replicon and coordinate
with the system `sort`, and streamed to standard output.

## Measured on the bundled genome

The Zymomonas mobilis ZM4 assembly that ships with this repository has five
circular replicons, 2,058,755 bases on the chromosome, and 2,001 annotated
genes. Designing Cas9 guides against it with a mismatch tolerance of 3 finds
249,861 distinct spacers and places all of them in about twelve seconds of wall
clock time on a 32 core desktop, half of whose cores Bowtie uses by default.
Filtering that set to guides with a
single genomic site, a single gene, full overlap with the gene body and a start
within the first 400 bases leaves 5,985 guides covering 2,000 genes.

The same pipeline has been run on genomes three orders of magnitude larger,
including a 900 Mb plant assembly with more than 30 million candidate sites,
which is what the streaming design above exists to support.

## Repository layout

The desktop application lives in `crispr_experiment.py`, and everything it
drives lives in `assets/`:

- `assets/find_guides.py` - candidate discovery and the top-level design run
- `assets/find_guides_spy.py` - the Cas9 path, which reports spacers in the orientation you order them in
- `assets/targets.py` - alignment, PAM validation, gene assignment and streaming output
- `assets/targets_spy.py` - the Cas9 variant of the same engine
- `assets/mismatch.py` - the activity model and variant selection
- `assets/mismatch_parameters.csv` - the fitted position and substitution weights
- `assets/assembly_finder.py` - NCBI downloads
- `assets/theme.py` - the suite's palette, type and shared widgets
- `assets/guide_schematic.py` - the drawing on the overview screen
- `assets/*_gui.py` - one page per tool
- `sequences/` - where assemblies are kept, with one included

## Known rough edges

`targets.py` defines `mismatches` both as a positional argument and as a
`--mismatches` option, which share a destination. Passing both is ambiguous, so
pass only the positional one.

The Cas9 path and the general path are separate scripts rather than one script
with a flag. They have diverged slightly, and the Cas9 path is the one that
reverse complements results back into ordering orientation.

The off-target check on the Tune activity page keeps variants that still bind
exactly one site inside exactly one gene, which is strict. Variants are dropped
silently from the table, and the full list of what was dropped and why is printed
to the console.
