# Examples

`run_examples.sh` runs every example in `docs/MANUAL.md` on the sample
alignment here. `api_example.py` is the Python API example.

```bash
bash examples/run_examples.sh                 # all examples, outputs in examples/out
bash examples/run_examples.sh quick shards    # only these
OUT=/scratch/ex bash examples/run_examples.sh # outputs elsewhere
```

The examples are: `quick`, `gz`, `legacy`, `paper`, `regions`, `shards`,
`resume`, `vote`, `api`. They need the tools listed in the manual, section 2;
`paper` also needs `mafft-ginsi`, and `resume` needs GNU `timeout` (Linux, or
`coreutils` on macOS). Each example checks what the manual claims for it, for
example that the merged shards equal the whole run, and prints the check.

## The sample alignment

`data/mir21.hg38.multiz30way.maf` holds five consecutive blocks of the UCSC
hg38 multiz30way alignment, covering hg38 chr17:59841194-59841698, around the
microRNA gene MIR21 (hsa-mir-21; the hairpin is about chr17:59841266-59841337).
The first block is 305 columns and 30 species; the other four are short (20 to
64 columns) and show how short blocks are handled.

- Source: `https://hgdownload.soe.ucsc.edu/gbdb/hg38/multiz30way/maf/chr17.maf`,
  read from byte offset 3477428215, the offset the UCSC API gives for this
  region (`https://api.genome.ucsc.edu/getData/track?genome=hg38;track=multiz30way;chrom=chr17;start=59841200;end=59841400`).
- Fetched 8 December 2026. The blocks are copied unchanged; only the header
  comment lines were added.
- Terms, checked 9 December 2026. The multiz30way download README says: "All
  the files in this directory are freely usable for any purpose. For data use
  restrictions regarding the individual genome assemblies, see
  http://genome.ucsc.edu/goldenPath/credits.html." The Conditions of Use page
  (https://genome.ucsc.edu/conditions.html) says the same: the data are freely
  available for any use, with restrictions on genome sequence data noted per
  species on the Credits page, and asks that data contributors be credited.
  So multiz30way itself is under no exception, but some of the 30 assemblies
  in it carry conditions. On the Credits page, the green monkey (chlSab2),
  proboscis monkey (nasLar1) and squirrel monkey (saiBol1) sequences are
  released "before scientific publication", and these and others (crab-eating
  macaque macFas5, and the 29 Mammals Project assemblies used here: armadillo
  dasNov3, bushbaby otoGar3, tarsier tarSyr2) are provided with this
  understanding, which applies to this file:

  > The data may be freely downloaded, used in analyses, and repackaged in
  > databases. Users are free to use the data in scientific papers analyzing
  > particular genes and regions if the provider of these data is properly
  > acknowledged. The center producing the data reserves the right to publish
  > the initial large-scale analyses of the data set, including large-scale
  > identification of regions of evolutionary conservation and large-scale
  > genomic assembly. Large-scale refers to regions with size on the order of
  > a chromosome (that is, 30 Mb or more). Any redistribution of the data
  > should carry this notice.

  This sample is one gene region of 504 bases, so it is within those terms as
  long as this notice travels with it. The other assemblies ask for the
  provider to be acknowledged and their publication cited; the Credits page
  lists each. Twelve of the 30 assembly names (aotNan1, cebCap1, cerAty1,
  colAng1, eulFla1, eulMac1, macNem1, manLeu1, micMur3, papAnu3, proCoq1,
  rhiBie1) do not appear on the Credits page, so their terms could not be
  read there.

`data/mir21.bed` is one region, the MIR21 hairpin, for the `--regions` example.

## Run times

All examples were run on a Linux machine (Intel i7-7800X) on 9 December 2026 with
ViennaRNA 2.7.2, the patched CPU SISSIz 3.0, R-scape 2.6.4 and MAFFT, and every
excerpt in the manual's sections 3, 6, 7, 8, 9 and 11 comes from those runs.
Each example's checks passed.

| Example | Seconds | Result |
| --- | --- | --- |
| quick | 170 | 1 scored, 0 TP |
| gz | 169 | `final.csv` identical to `quick` |
| legacy | 0.4 | nothing scored: Java splits UCSC blocks at `i` lines |
| paper | 247 | 33 scored, 1 TP: the MIR21 hairpin |
| regions | 339 | `--regions` keeps block 1, `--chrom chr17` all five |
| shards | 240 | merged shards identical to `quick` |
| resume | 468 | resumed run identical to `quick` |
| vote | 744 | three `--paper` seeds all call the hairpin; vote 3 of 3 |
| api | 170 | as `quick` |

In `resume`, the example prints `exit 124`: that is `timeout` reporting that it
sent the signal. PyECSFinder itself exits with 130 when interrupted.

The examples were first checked end to end on a Mac with the test suite's
stand-in tools (`tests/fakes/fake_tool.py`); those runs test the commands only,
and none of their output is in the manual.
