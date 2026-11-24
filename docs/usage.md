# AmpliTrim: user guide

The short version is in the [README](../README.md); this is the full guide.

## Install

Requirements: Python 3.9 or later and [vsearch](https://github.com/torognes/vsearch) on `PATH`.

**Linux and macOS**

```bash
conda create -n amplitrim python=3.12 -y && conda activate amplitrim     # or any Python 3.9+ environment
conda install -c bioconda vsearch                                         # or: apt install vsearch / brew install vsearch
pip install amplitrim
```

Or in one step from [Bioconda](https://bioconda.github.io/recipes/amplitrim/README.html), which also installs vsearch (Linux and macOS, including Apple Silicon):

```bash
conda create -n amplitrim -c conda-forge -c bioconda amplitrim
conda activate amplitrim
```

Bioconda does not build vsearch for Windows, so `conda install amplitrim` fails there with `nothing provides vsearch`. On Windows use the `pip` route below, or WSL (Ubuntu) and the commands above.

The figure `summary.png` needs matplotlib, which is optional: `pip install "amplitrim[plot]"`. Without it AmpliTrim writes `REPORT.md` and `summary.json` as usual and says that no figure was drawn.

**Windows** (Anaconda or Miniconda Prompt). The Python packages all have Windows builds on PyPI, so use `pip` inside a conda
environment. vsearch comes from its own Windows download.

```bat
conda create -n amplitrim python=3.12 -y
conda activate amplitrim
pip install amplitrim
```

To work on the code instead, clone the repository and run `pip install -e ".[test]"` in its folder (`conda env create -f environment.yml` makes a development environment that does the same). Then install vsearch:

1. Download `vsearch-2.32.0-win-x86_64.zip` (or the newest `win-x86_64` zip) from
   <https://github.com/torognes/vsearch/releases> and unzip it, for example to `C:\tools`. Keep its `bin` folder intact:
   `vsearch.exe` needs `zlib1.dll` and `libbz2.dll` next to it. 
2. Put that folder on the PATH, for the current prompt: `set PATH=%PATH%;C:\tools\vsearch-2.32.0-win-x86_64\bin` (to make it
   permanent, add it under Windows' Environment Variables rather than with `setx`, which can truncate a long PATH).
3. Check it with `vsearch --version`.

Then `amplitrim --input-dir C:\data\reads --work-dir C:\data\work --out-dir C:\data\report`. The work
folder is opened by the Windows build of vsearch, which reads file names in the system's ANSI code page: accented letters from
your code page work and anything else is refused with a clear message (use a plain folder such as `C:\amplitrim_work`). Quote
paths that contain spaces. WSL2 with a Linux conda is the alternative if anything here fails.

Tested on Linux and on Windows 11 (conda, Python 3.12, vsearch 2.32.0), including paths with spaces and accented letters, the error messages and exit codes. macOS is expected to work.  The GitHub Actions workflow in `.github/workflows/` runs the tests on Linux, macOS and Windows (Python 3.9 and 3.12; also 3.10 and 3.11 on Linux).

AmpliTrim analyses a deterministic subsample of at most 50,000 read pairs, so the run time and the memory use do not keep growing with the size of your dataset. On a desktop PC (Windows 11, 8 cores, 43 GB of RAM, vsearch 2.32.0), AmpliTrim 0.2.0 took 34 to 54 seconds and used at most 292 MB of memory on three real datasets of 43,922 to 49,080 read pairs (one run each). The longest run was a dataset where `maxEE` is relaxed (4,8), because the search is then repeated.

## Input

A folder of paired FASTQ files (gzipped or not) named `sample_R1.fastq.gz` / `sample_R2.fastq.gz`, `sample_1.fastq.gz`,
SRA-style `sample_1_fastq.gz`, or Illumina-style `sample_S1_L001_R1_001.fastq.gz`.

- **Adapters and primers must already be removed** (for example with cutadapt).
- **Removing them is a separate step.** cutadapt does it (`pip install cutadapt`; it has Windows builds). With known
  primers, `-g`/`-G` remove them and anything before them, and `-a`/`-A` with the reverse-complemented primers
  remove read-through and the adapter after it:
  `cutadapt --times 2 -g FWD -G REV -a RC_REV -A RC_FWD --discard-untrimmed -m 50 -o out_R1.fastq.gz -p out_R2.fastq.gz in_R1.fastq.gz in_R2.fastq.gz`
  (`--times 2` matters: by default cutadapt removes only one adapter per read, so a read with a primer and read-through would keep one).
  With adapters only, use `-a ADAPTER -A ADAPTER` (TruSeq: `AGATCGGAAGAGC`; Nextera: `CTGTCTCTTATACACATCT`; check
  your library prep). 
- **Do not quality-trim the reads.** AmpliTrim measures how quality falls along the reads and which
  amplicon lengths overlap, and DADA2 does its own quality control with `truncLen`, `maxEE` and `truncQ`.
  Trimming first would hide exactly what AmpliTrim needs to see.
- **The forward read must be R1 in every pair.** If your pairs were sequenced in both orientations, put them the
  same way round first (swap R1 and R2 in the reversed pairs).
  Otherwise R1 and R2 swap roles in some pairs and the truncation lengths no longer mean what they say.
- Read lengths may differ, for example after adapter read-through trimming. DADA2 discards reads shorter
  than `truncLen`, and the report says how many pairs that costs.

Run AmpliTrim after adapter and primer removal and before `filterAndTrim`.

## Arguments

Three are required (`--input-dir`, `--work-dir`, `--out-dir`) and three are optional (`--its`, `--min-overlap`, `--verbose`); see the [README](../README.md#options).

`--work-dir` holds intermediate files (the subsample, trimmed and merged reads) and can be deleted afterwards. It is required, and it has no default inside the output folder, for a reason that applies to Windows. The Windows build of vsearch opens files by their names in the system's ANSI code page. Accented letters from your code page work, and any other character is refused with a clear message. Use a plain folder such as `C:\amplitrim_work`.

**`--its`.** (0.3: maxEE is computed for ITS too; 0.4.1: the report advises trimming the poor read ends of paired-end ITS reads whatever share passes at maxEE 2,2; see [How maxEE is chosen](#how-maxee-is-chosen) and [Trimming poor ITS read ends](#trimming-poor-its-read-ends-amplitrim-trim).) By default AmpliTrim treats the amplicons as roughly the same length (16S, 18S and most other regions): it measures their lengths and searches for truncation lengths. Where amplicon lengths vary a lot (ITS), a fixed `truncLen` would discard every read shorter than it, so DADA2's own ITS workflow does not use one. `--its` evaluates exactly that workflow, with its settings (`maxN = 0`, `truncQ = 2`, `minLen = 50` and `maxEE = c(2,2)`). Each read is cut at its first base of quality 2 or below (`truncQ = 2`, DADA2's permissive default, so only the very worst tails are cut). A pair is then kept if both reads are at least 50 nt long (`minLen`), contain no N and are within `maxEE`. A read with a noisy tail is not shortened: it is dropped when its expected errors exceed `maxEE`. AmpliTrim reports the expected share of pairs that pass and merge, and recommends no fixed truncation length. The ITS report also shows **where the pairs go** (too short after the cut, containing an N, over `maxEE`, passing but not merging). It also says what share of the reads would pass the same filter if you used the forward reads alone. DADA2's author calls this "totally reasonable" when the reverse reads are poor (issue #236, 2017). On the two ITS datasets we tested, the filter rows match DADA2's own filter exactly, and the merging rows are an upper bound that can be far too high: DADA2 merged 46.9% of the pairs where 72.4% was estimated, and 14.0% where 82.1% was estimated. DADA2's own `mergePairs` allows no mismatch in the overlap, while the estimate uses a tolerant merge, as pipelines that merge before denoising do. Rely on the share that passes the filter and on the forward-only share, and read the merging rows as a ceiling. The figures, and where DADA2 loses the rest of the pairs, are on the [validation page](https://github.com/paytonyau/amplitrim-validation/blob/main/docs/validation.md#its---its).

**`--min-overlap`.** The minimum overlap, in nt, between the forward and the reverse read: a whole number from 12 to 20. The default is 12, DADA2's default for `mergePairs`. It sets the shortest total length the cut-points must reach (the longest amplicon plus this overlap), it is used in the merge tests, and it is reported as `minOverlap`. A larger value needs more bases from the noisier read ends. On the simulated demo, 20 instead of 12 raised the recommended total length by 8 nt (230/216 became 231/223) and lowered the expected share of pairs that pass and merge from 89.3% to 88.2%. Use the same value as the `minOverlap` of your DADA2 `mergePairs` call, because merging is tested under the same rule. The validation used 12 for every analysis, and the default was tested later on four mock communities (DADA2 at 10, 12, 15, 20 and 25 nt; validation archive, `TEST_REGISTER.md`, section 27): at the same cut, 10 nt gave exactly the same ASVs as 12, a longer overlap did not make the result more accurate, and 15 instead of 12 cost 1 to 18 points of merged share (and was not possible on one dataset whose reads are only just long enough). In simulation, a long perfect repeat across the overlap was the one case where a longer overlap helped, so a larger value (up to 20) is worth trying for amplicons that contain such repeats.

## What AmpliTrim recommends

| Setting | How it is chosen |
|---|---|
| `truncLenF`, `truncLenR` | Searched on your reads (see [How it works](#how-it-works)) |
| `maxEE` | Per read, the limit that covers three quarters of the reads at the recommended cut, never below 2, with no upper limit ([how maxEE is chosen](#how-maxee-is-chosen)) |
| `minOverlap`, `maxMismatch` | `12` (or the value of `--min-overlap`, 12 to 20) and `0`; 12 and 0 are DADA2's defaults for `mergePairs` |

These are DADA2 settings, for DADA2 in R or in QIIME 2's DADA2 plugin. QIIME 2 also offers Deblur, which is a different method: it takes single or already merged reads, trims them all to one length (`--p-trim-length`), and has no `truncLenF`, `truncLenR` or `maxEE`, because its quality filtering is a separate step. AmpliTrim's recommendations therefore do not apply to Deblur, and we have not tested AmpliTrim with it. The amplicon lengths in the report may help you choose a trim length, but AmpliTrim does not recommend one. See the QIIME 2 documentation for Deblur.

## Output

| File | Contents |
|---|---|
| `REPORT.md` | The recommended settings, what to expect, warnings, what other `maxEE` values would keep, and how the settings were chosen |
| `summary.json` | The same result for programs (below) |
| `summary.png` (only if matplotlib is installed) | Your amplicon lengths, the share of usable read pairs by total trimmed length, and how expected errors accumulate along the reads, with the `maxEE` line and the recommended cuts |

Exit status: `0` recommendation made, `2` nothing tested could merge your longest amplicons (the files are still written, and `recommended` is `null`), `3` bad input or missing tool (nothing is written; the message is on stderr).

### `summary.json`, for scripts and workflow managers

`schema_version` is 1: keys may be added within a version, never removed or renamed.

| Key | Meaning |
|---|---|
| `schema_version` | `1` |
| `maxEE_rule.relaxed` | `true` if the rule gave a limit above 2 and `maxEE` was relaxed from 2 |
| `maxEE_rule.pass_rate_at_maxEE_2` | The share of pairs that passed at `maxEE` 2 with the best truncation at 2 (`null` if none did) |
| `maxEE_rule.percentile`, `.cap`, `.warn_above` | The percentile of the rule (0.75), its cap (`null`: the rule has none) and the limit above which the report adds a note (5) |
| `maxEE_rule.cut_measured_at`, `.percentile_expected_errors` | The cut at which the reads were measured, and the 75th percentile of the expected errors of the forward and the reverse reads there (`null` for ITS) |
| `recommended` | `null` if nothing could merge your longest amplicons; otherwise the settings below |
| `recommended.truncLenF`, `.truncLenR` | DADA2 `truncLen` (0 and 0 with `--its`: no fixed truncation length) |
| `recommended.maxEE_f`, `.maxEE_r` | The `maxEE` of the recommendation, always one number each |
| `recommended.maxEE` | The same as one number when both reads share it, a pair otherwise (kept for older scripts; prefer `maxEE_f` and `maxEE_r`) |
| `recommended.minOverlap`, `.maxMismatch` | The `mergePairs` settings assumed (12, or the value of `--min-overlap`, and 0) |
| `recommended.estimated_yield` | Expected share of pairs that pass and merge (an optimistic estimate; see Limitations) |
| `recommended.longest_mergeable_insert` | The longest amplicon these settings can merge, in nt |
| `recommended.minLen` | Only with `--its` |
| `maxEE_rule.measured_on`, `.computed_max_ee` | Where the rule measured the reads (`reads at the cut` for 16S, `reads after the truncQ = 2 cut` for ITS) and the maxEE it computed (0.3) |
| `trim_advice` | Only with `--its` (0.4.1: unless every pair passes, or `--trim-advice-below` is set lower and more pass): `window`, `quality`, `below`, `pass_rate_default`, and the predicted `pass_rate`, `merge_rate` and `yield_est` after the trim; `checked` is `true`: the predicted pass rate was checked against DADA2 (validation archive, sections 41 and 42) (0.3) |
| `its` | Only with `--its`: where the pairs go, as shares of the pairs analysed (`too_short`, `has_n`, `over_maxEE`, `pass`, `pass_not_merged`, `pass_and_merged`) and `forward_only_pass`, the share of forward reads that would pass the same filter |
| `longest_amplicon`, `pairs_analysed`, `data`, `warnings` | What was measured, and anything worth checking |
| `maxEE_table` | What other `maxEE` values would keep, at the recommended truncation |

In QIIME 2's `dada2 denoise-paired`, `truncLenF`, `truncLenR`, `maxEE_f` and `maxEE_r` are `--p-trunc-len-f`, `--p-trunc-len-r`, `--p-max-ee-f` and `--p-max-ee-r`. Reading the settings in Python:

```python
import json
rec = json.load(open("report/summary.json"))["recommended"]
print(rec["truncLenF"], rec["truncLenR"], rec["maxEE_f"], rec["maxEE_r"])
```

A Nextflow process, as a sketch (it has not been run in a real pipeline; adapt it). Exit status 2 is a failure to Nextflow by default; use `errorStrategy` if the pipeline should continue without a recommendation.

```groovy
process AMPLITRIM {
    input:
    path reads                      // a folder of paired FASTQ files, primers and adapters already removed

    output:
    path "report/summary.json", emit: summary
    path "report/REPORT.md",    emit: report

    script:
    """
    amplitrim --input-dir ${reads} --work-dir work --out-dir report
    """
}

workflow {
    AMPLITRIM(Channel.fromPath(params.reads, type: 'dir'))
    settings = AMPLITRIM.out.summary.map { new groovy.json.JsonSlurper().parseText(it.text).recommended }
    // settings.truncLenF, settings.truncLenR, settings.maxEE_f, settings.maxEE_r go to the DADA2 step
}
```

## Using AmpliTrim from Python

`amplitrim.api.recommend()` does what the command line does and returns the answer, for a script or a workflow wrapper:

```python
from amplitrim.api import recommend

result, report, summary = recommend("reads/", "work/", "report/", its=False, min_overlap=12)
print(summary["recommended"])            # None when nothing could merge the longest amplicons
```

It writes `REPORT.md`, `summary.json` and, with matplotlib installed, `summary.png` to the output folder, and returns the result object, the path of the report and the parsed `summary.json`. It raises `PipelineError` or `RuntimeError` for bad input or a missing vsearch, where the command line prints the message and exits with status 3.

## How it works

1. A shared, deterministic subsample of the reads is taken.
2. Amplicon lengths are measured from the pairs that overlap at full read length.
3. The shortest total length (`truncLenF + truncLenR`) that can merge your longest amplicons is computed
   exactly: the amplicon plus the minimum overlap. Shorter totals are never tested.
4. Totals are tested upward from there. For each total, the forward/reverse split matters, so several splits
   with a high quality-filter pass rate are tested. That pass rate is computed exactly for every split at
   once. Each candidate gets a DADA2-style filter (`maxEE`, `truncQ`, `maxN`) and a vsearch merge test. The
   search stops once a longer total no longer improves the yield.
5. Among the settings whose yield is within the tolerance of the best, the one with the shortest overlap
   is recommended.

## When it matters

What matters is the overlap left after truncation, not the region. With a short overlap (for example V3-V4
amplicons on 2x250 reads, 12-20 nt) the choice decides the outcome: in simulated reads vsearch merged 39%
of pairs at a 12 nt overlap, 93% at 16 nt and 99.5% at 20 nt. With 130 nt or more of overlap (V3-V4 on
2x300 reads, V1-V2 or V4 on 2x250) essentially every pair merges at any sensible truncation, and there is
little to decide. Amplicons longer than the reads can span cannot be merged by any setting; AmpliTrim then
reports that no setting can cover them, and warns when many of your pairs look like this.

## Choosing the cut-points

Two things pull against each other. Species differ in the length of their 16S region, and the longest regions need the longest reads
to merge at all: two reads truncated to a total of T nt can merge an amplicon only if it is at most T - 12 nt (DADA2 needs a 12 nt
overlap), so the settings must be long enough for the long ones. But quality falls toward the read ends (the reverse read usually first), and
the more of that tail you keep, the more reads fail the `maxEE` filter and the more mismatches sit in the overlap.

What AmpliTrim does: it takes the longest amplicon from your own reads (setting aside the longest 0.2%), which gives the
shortest total that can cover it; it counts exactly, for every forward/reverse split of the total, how many pairs pass your `maxEE`, so each
read is cut where its own quality allows; and among settings with similar yield it prefers the smallest overlap, which relies least on the noisy ends.
The third panel of `summary.png` shows the quality side: how expected errors accumulate along each read, the `maxEE` line, and where the cuts fall.

Leaving amplicons out loses those taxa for good (in a test on a mock community no taxon longer than T - 12 nt was ever found), so the choice is between long-16S taxa and cleaner reads. AmpliTrim sets aside only the longest 0.2% of amplicons and has no option to change that. A small share of much longer amplicons (for example eukaryotic 18S amplified by the same primers) can therefore force long, noisy reads on the whole dataset. On one validation mock community, leaving out the longest 1% would have raised the merged share from 57% to 90%. If that is your case, remove the off-target reads before running AmpliTrim.

## How maxEE is chosen

AmpliTrim recommends `maxEE` as well as the truncation, in two steps. It first finds the best truncation at `maxEE` 2, DADA2's default, which DADA2's author calls "a good general purpose value". Then, at that cut, it measures the expected errors of every read and sets, for each read direction, the limit that covers three quarters of its reads: `int` of the 75th percentile of their expected errors, plus 1, never below 2. There is no upper limit: the limit is what the reads need, and the report adds a note when it goes above 5. If the result is (2,2), nothing changes; otherwise the search is repeated at it, because a looser limit can let a different cut win. If nothing passes at `maxEE` 2, the reads are measured at the shortest cut that covers your amplicons, judged at `maxEE` 5; that value only decides where to look. ITS is not adjusted, because its reads are not cut at a common position.

**How much to trust it.** The rule follows the advice of DADA2's author, who wrote that relaxing `maxEE` somewhat is also OK (GitHub issue #2136), but it is AmpliTrim's own. Its relaxing part was tested independently, by a collaborator, on two gut datasets (it merged 10.9 and 3.1 points more pairs than `maxEE` 2 with the community profiles unchanged, and on simulated reads it was as accurate as `maxEE` 2), but not on a real mock community with poor reads. The report shows what a looser limit costs in the expected errors of the kept reads. AmpliTrim does not measure accuracy, so if it matters for your study, check a looser `maxEE` on a mock community. The evidence, with what held and what did not, is on the [validation page](https://github.com/paytonyau/amplitrim-validation/blob/main/docs/validation.md#maxee).


**ITS (0.3).** ITS reads are not cut at a common position, so the rule is measured on each read after DADA2's `truncQ = 2` cut (the read stops before its first base of quality 2 or below), over the reads that keep at least `minLen` bases, with the same percentile and rounding. On good reads it gives 2,2. AmpliTrim advises trimming the poor read ends first (0.4.1: for all paired-end ITS reads; 0.3 did so only when fewer than half the pairs passed at 2,2, a line that was never tested as a threshold) and keeps maxEE at 2 for the trimmed reads; the report measures the rule on the trimmed reads and says so if it would give more than 2,2. The rule on the untrimmed reads is reported as a second option. Both were tested on four fungal mock communities in the validation archive (register sections 33 to 46): the rule and the trim were safe on all of them, and the trim kept 5 to 57 points more pairs and found more of the expected members where maxEE 2,2 lost some. Where your reads already pass above 90% the trim can recover only the pairs that fail and the report calls it optional.

## Settings you can set yourself (0.4)

AmpliTrim chooses every setting from your reads, but you can set any of them; the report then works with your value and says so ("Settings you chose"), naming the tested value where it differs. `summary.json` lists them under `settings_given`.

| Option | DADA2 setting | Default (tested) |
|---|---|---|
| `--max-ee F[,R]` | `maxEE` | computed from the reads |
| `--trunc-len F,R` | `truncLen` (16S; that cut is evaluated instead of searched) | searched |
| `--trunc-q Q` | `truncQ` | 2 |
| `--min-len N` | `minLen` (with `--its`) | 50 |
| `--max-mismatch N` | `mergePairs(maxMismatch)` | 0 |
| `--max-pairs N` | (the read pairs analysed) | 50,000 |
| `--trim-window N`, `--trim-quality Q` | the trim AmpliTrim advises and predicts (with `--its`) | 4 and 15 |
| `--trim-advice-below SHARE` | when the trim is advised (with `--its`): below this share of pairs passing at maxEE 2,2; 1 means always, 0.5 is the rule of 0.3 | 1 |

What the validation found at other values (sections 26 to 44), which the report repeats when you choose them: `truncQ` 3 to 6 changed nothing on the data tested, 7 was safe there but is not advised (DADA2's authors advise against `truncQ`, because the length variation lowers DADA2's sensitivity; DADA2 issue #1884), and 8 and above lost true members; `minLen` 20 and 100 were safe and 150 lost short amplicons; `maxMismatch` above 0 let false sequences through on ITS; of twelve trims, window 4 at mean quality 15 kept the most pairs while staying safe. AmpliTrim's predictions were checked against DADA2 at all of these values (one setting changed at a time). The trim is not advised for single-end (forward-only) reads.

## Trimming poor ITS read ends (`amplitrim trim`)

```
amplitrim trim INPUT_DIR OUTPUT_DIR [--window 4] [--quality 15]
```

Every FASTQ file in `INPUT_DIR` is written to `OUTPUT_DIR` under the same name, read for read, so the pairs stay in order. Each read is cut before the first window of 4 bases whose mean quality is below 15; a read with no such window is kept whole. A single low base does not cut the read, because the window averages it with its neighbours; a run of low bases does. For example, with qualities 38 38 37 36 35 **12** 34 33 30 28 14 12 10 11 9 8, the windows starting at bases 1 to 10 all average 15 or more, the window of bases 11 to 14 averages 11.75, and the read keeps bases 1 to 10. Each read gets its own cut, so good reads are kept whole and fading reads lose only their poor end. `amplitrim_trim.json` records, per file, the reads, the reads cut, and the bases before and after.

Then run DADA2 on the trimmed files with the settings of the report (no truncation, `truncQ = 2`, `minLen = 50`, maxEE 2,2); reads trimmed below `minLen` are dropped there. Window 4 and mean quality 15 are the tested values: mean quality 10 kept fewer pairs, and 20 and 25 lost true members or let false sequences through. Window sizes other than 4 were not tested.

## Limitations

- **The yield is optimistic: use it to compare settings, not as the retained fraction.** It is measured on the raw reads with vsearch, before DADA2 denoises them. DADA2 requires zero mismatches in the overlap and cannot confirm a sequence it sees about once, so diverse samples keep fewer reads. On a real 36-sample soil study the estimate was 98% for the recommended settings while DADA2 merged 64%. What the estimate predicted well was the cost of changing the settings. Run DADA2 once with the recommended settings to confirm them.
- **The yield counts chimeras, and pairs that merge at the wrong offset, as usable.** In simulation, merges at the wrong length were 0.00% at the 12 nt minimum overlap, except when a long perfect repeat lay across the overlap. In that case a longer overlap helped. On real soil V4 reads they were 0.00% at every cut tested, against a reference of full-length merges.
- **Only read quality and mergeability are assessed, not taxonomic accuracy.**
- **A tail of much longer amplicons** can force long reads on the whole dataset (see [Choosing the cut-points](#choosing-the-cut-points)).
- **Reads of mixed lengths** cost pairs: DADA2 discards reads shorter than `truncLen`, and the report says how many. On two validation datasets with trimmed reads, no fixed truncation merged more pairs than the recommended cut.
- **It needs overlap and clean input:** primers and adapters removed, the forward read as R1, no quality trimming (see Input).
- **Validated on Illumina MiSeq and NovaSeq data only;** other platforms are untested.
- **ITS trim:** tested on ITS1 and ITS2 mock communities sequenced on MiSeq (2×195 to 2×300 nt); its predicted pass rate in the report was checked against DADA2 on twelve ITS datasets (the largest difference 0.11 points), and it does not help full-length ITS, whose pairs are lost at merging, not at the filter.

## Development

```bash
pip install -e ".[test]"
pytest tests/
```

The tests need vsearch on `PATH`, except `tests/test_maxee.py` (the `maxEE` rule), which replaces vsearch with a stand-in.
