# Seedweave 0.1.0

## Algorithm

Seedweave is a CPU mapper implemented in C++17. Python handles the manifest and compressed FASTQ input; all mapping logic is in C++. It does not call, link, or include another mapping program. No GPU is used.

### Reference index

Contigs are concatenated with 64 N bases between them, with their names and boundaries retained separately. Every valid canonical 16-mer is indexed. Each 64-bit entry packs a 32-bit seed key and a position/orientation word. Three stable parallel radix passes sort the entries by seed key. A 22-bit prefix directory narrows binary searches to short ranges. Occurrence lists retain seed multiplicity. The index is rebuilt for every invocation; there are no precomputed reference indexes or reference-specific answers.

### Illumina seeding and extension

Reads supply canonical seeds every four bases. Rarer seeds are examined first. Hits on nearby alignment diagonals are clustered, with distinct-seed support, query coverage, and seed rarity contributing to ranking. Work is bounded by occurrence, hit, and candidate limits. Up to 96 coarse candidates are retained; up to 24 receive alignment scoring after mate compatibility is considered.

Weakly seeded reads also try 14-mers every five bases. The 16 possible two-base extensions of each 14-mer are looked up in the same 16-mer index, accounting for both orientations. This fallback needs no additional reference index.

Ungapped comparisons handle nearly exact candidates. A multiword Myers bit-vector recurrence computes query-global, reference-semiglobal edit distances for other candidates. Banded dynamic programming traces selected alignments. Nearby competing alignments are rescored using base qualities and affine-style gap costs: a gap costs 1.4 plus 0.35 per additional base. Mismatch weights use quality-derived error probabilities with a 0.005 floor for donor differences; this floor is a heuristic, not a fitted donor genotype. Both read orientations are evaluated.

### Pairing and confidence

Inward-facing same-contig placements are evaluated jointly. Alignment costs are combined with a modest fragment-size penalty, `min(6, 0.1*z*z)`, where `z` is the deviation from the estimated insert-size center divided by its spread. Confident first-batch pairs estimate the median insert length and 1.4826 times its median absolute deviation. Initial defaults are 350 and 90 bases. A confident mate can trigger a bounded local bit-vector search to rescue its partner.

Illumina MAPQ is based on the cost gap to a competing placement, scaled by 20 and capped at 60, with an additional reduction for poor alignment fit. Alternatives include compatible pairs and penalized independent placements. The final implementation uses this score-gap method; a normalized competitor-mass experiment was rejected after reducing development F1.

MAPQ 20 or higher additionally requires a verified exact observed 31-base sequence unique in the full reference. Every 31-base window in the chosen alignment's exact-match runs is eligible for this check. Up to three internal 16-mer anchors select an efficient occurrence list; full 31-base comparisons count both reference orientations. This examines all reference occurrences in that list, not merely retained mapping candidates. An excessively frequent list is treated conservatively. Either mate can supply the evidence for a proper pair; otherwise each read needs its own evidence. Reads without the evidence are capped at MAPQ 19. MAPQ 255 is never used.

### ONT and HiFi

ONT and HiFi use seeds every 10 and 14 read bases, respectively. Seed occurrences above 80 are omitted. Diagonal clusters propose loci; a bounded predecessor search chains collinear hits, with penalties for diagonal changes and long gaps. Chaining retains nearby competing loci, including alternatives within the same coarse diagonal cluster. Chain support, read coverage, and the best competing locus determine confidence. Weak chains receive low confidence, and fewer than three chained anchors produce an unmapped record.

Nonoverlapping exact anchors are joined with banded global dynamic programming. The band follows the query/reference length ratio. Read ends extend from the terminal anchors, respecting contig boundaries. Large unsupported gaps exceeding the DP length, band, or cell limits receive explicit coarse M/I/D bridges. The output is one primary alignment per read; no supplementary records are emitted.

## Workflow

Inputs are an uncompressed reference FASTA, a one-row tab-separated manifest with `sample`, `tech`, and `files`, the named compressed or plain four-line FASTQ files, an output SAM path, and a CPU-thread count.

- `build.sh` compiles `mapper.cpp` with `g++ -O3 -std=c++17 -fopenmp -pthread -DNDEBUG mapper.cpp -o seedweave`. Its working directory and build output are inside the tool directory.
- `run.sh` locates the tool and invokes `stream.py`. It can invoke the build script if the binary is absent.
- `stream.py` validates and reads the manifest and FASTQ records, normalizes sequence case, and streams names, sequences, and qualities to C++. At thread counts above one, one core is reserved for this producer and the C++ parallel regions use the remaining cores. A larger pipe buffer permits decompression and mapping to overlap when the OS allows it. At one thread, decompression finishes into a temporary stream before mapping starts.
- `mapper.cpp` loads the reference, builds the index, maps batches, estimates the paired library when applicable, and writes SAM. Output includes contig headers, one primary record per input read, mate fields, and CIGARs. Paired QNAMEs omit `/1` and `/2`; mate flags distinguish the records. SEQ and QUAL are `*`.
- `tool.json` declares separate CPU/DNA profiles for Illumina, ONT, and HiFi.
- `tests/check_myers.cpp` and `tests/check_long.cpp` are optional development checks. They are not part of the runtime pipeline and need no truth file.

### Development commands

Commands below were run from the writable `work/` directory. Build commands were repeated after source changes. Temporary SAMs, logs, scoring outputs, and diagnostic executables were kept outside `mapper/`.

```bash
mapper/build.sh
/usr/bin/time -v mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv dev_v1.sam 8 > dev_v1.stdout 2> dev_v1.log
/usr/bin/time -v mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv dev_v2.sam 8 > dev_v2.stdout 2> dev_v2.log
/usr/bin/time -v mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv dev_v3.sam 8 > dev_v3.stdout 2> dev_v3.log
/usr/bin/time -v mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv dev_v5.sam 8 > dev_v5.stdout 2> dev_v5.log
/usr/bin/time -v mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv dev_v6.sam 8 > dev_v6.stdout 2> dev_v6.log
/usr/bin/time -v mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv dev_v7.sam 8 > dev_v7.stdout 2> dev_v7.log
/usr/bin/time -v mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv dev_v8.sam 8 > dev_v8.stdout 2> dev_v8.log
/usr/bin/time -v mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv dev_v9.sam 8 > dev_v9.stdout 2> dev_v9.log
/usr/bin/time -v mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv dev_v10.sam 8 > dev_v10.stdout 2> dev_v10.log
cmp dev_v9.sam dev_v10.sam
/usr/bin/time -v mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv dev_v11.sam 8 > dev_v11.stdout 2> dev_v11.log
/usr/bin/time -v mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv dev_v12.sam 8 > dev_v12.stdout 2> dev_v12.log
```

A fresh directory was populated with only the runtime source, scripts, metadata, and report, using this exact preparation:

```python
from pathlib import Path
import shutil
p = Path('fresh_build/mapper')
p.mkdir(parents=True, exist_ok=True)
for name in ['build.sh', 'run.sh', 'mapper.cpp', 'stream.py', 'tool.json', 'NOTES.md']:
    shutil.copy2(Path('mapper') / name, p / name)
```

The fresh build and final timed run were:

```bash
fresh_build/mapper/build.sh
/usr/bin/time -v fresh_build/mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv dev_final.sam 8 > dev_final.stdout 2> dev_final.log
python3 -c "import sys; sys.path.insert(0, '..'); import score; print(score.score_run('../dev/mini', 'dev_final.sam', '../dev/mini', 0))"
```

Earlier SAMs were scored by the same supplied module, using a Python heredoc containing this call pattern, with the SAM filename changed to the relevant version:

```python
import sys, json
sys.path.insert(0, '..')
import score
r = score.score_run('../dev/mini', 'dev_v3.sam', '../dev/mini', 0)
print(json.dumps(r, indent=2))
```

The local diagnostic command `python3 analyze.py dev_v3.sam` and analogous calls for versions v1, v2, and v11 used `score.load_truth` and `score.tally_records` to inspect error counts by confidence. Development truth was read only by these external checks and the official scorer. No mapper source reads truth or embeds development placements.

Kernel checks were first run as local `test_myers.cpp`, `test_long.cpp`, and `test_long_edits.cpp` executables using `g++ -O2 -std=c++17 -fopenmp`. The final archived checks were run with these exact commands:

```bash
g++ -O2 -std=c++17 -fopenmp mapper/tests/check_myers.cpp -o check_myers_final && ./check_myers_final
g++ -O2 -std=c++17 -fopenmp mapper/tests/check_long.cpp -o check_long_final && ./check_long_final ../dev/mini/ref.fa && ./check_long_final ../dev/mini/ref.fa edits
```

The bit-vector check compares against independent scalar dynamic programming on 20,000 generated string problems. The long kernel check takes substrings only from the supplied reference, at lengths 500, 12,000, and 95,000 where they fit, in both orientations and both technology modes. Its `edits` option applies deterministic insertion, deletion, and substitution patterns to those substrings. These are algorithm checks, not additional biological benchmark datasets or measurements of ONT/HiFi accuracy.

A sanitizer build was checked on the first 10,000 unchanged supplied pairs:

```bash
g++ -O1 -g -std=c++17 -fopenmp -fsanitize=address,undefined -fno-omit-frame-pointer mapper/mapper.cpp -o debug_seedweave
python3 - <<'PY' | ASAN_OPTIONS=detect_leaks=1:abort_on_error=1 ./debug_seedweave ../dev/mini/ref.fa illumina smoke/asan.sam 7 > smoke/asan.stdout 2> smoke/asan.log
from pathlib import Path
import sys
from mapper.stream import feed
feed(sys.stdout.buffer, [Path('smoke/check_1.fastq.gz'), Path('smoke/check_2.fastq.gz')], 'illumina')
PY
```

The smoke files contain unchanged prefixes of the supplied FASTQs: 1,000 read-1 records for the single-end dispatch tests, and 10,000 paired records for the thread and sanitizer tests. One-file manifests labeled ONT or HiFi and a paired Illumina manifest name those files. Final entry-point checks used:

```bash
fresh_build/mapper/run.sh ../dev/mini/ref.fa smoke/ont.tsv smoke/ont_final.sam 8 > smoke/ont_final.stdout 2> smoke/ont_final.log
fresh_build/mapper/run.sh ../dev/mini/ref.fa smoke/hifi.tsv smoke/hifi_final.sam 8 > smoke/hifi_final.stdout 2> smoke/hifi_final.log
fresh_build/mapper/run.sh ../dev/mini/ref.fa smoke/paired.tsv smoke/thread1_final.sam 1 > smoke/thread1_final.stdout 2> smoke/thread1_final.log
fresh_build/mapper/run.sh ../dev/mini/ref.fa smoke/paired.tsv smoke/thread8_final.sam 8 > smoke/thread8_final.stdout 2> smoke/thread8_final.log
cmp smoke/thread1_final.sam smoke/thread8_final.sam
```

The single-end smoke CIGARs were checked with the supplied `score.cigar_lengths`, requiring 100 consumed query bases, positive reference spans and positions, and no paired-read flags. These checks deliberately use supplied short reads and do not measure real long-read quality.

## References

Gene Myers (1999), “A fast bit-vector algorithm for approximate string matching based on dynamic programming,” *Journal of the ACM* 46(3), 395–415. [DOI: 10.1145/316542.316550](https://doi.org/10.1145/316542.316550). This is the research basis for the edit-distance bit-vector recurrence; bibliographic details were verified through public search. The remaining index, voting, pairing, chaining, and orchestration code was written for this task. No competing mapper implementation was inspected or included. No external code or packages were downloaded.

## Development results

All mapping-quality measurements below use the supplied yeast development dataset: 300,000 pairs, 600,000 reads, 100 bases per read. Timings include startup, decompression, reference loading, index construction, mapping, and SAM output, at a thread argument of eight. They are individual local observations. The OS page cache was not flushed, and timing variation should not be interpreted as a controlled speed comparison.

| Development change | F1 | Precision | Recall | Best MAPQ threshold | Wall seconds | Peak RSS KiB |
|---|---:|---:|---:|---:|---:|---:|
| v1: initial version, before recurrence correction | 0.957891 | 0.958106 | 0.957675 | 0 | 7.93 | 206180 |
| v2: corrected bit-vector recurrence | 0.970986 | 0.970993 | 0.970978 | 0 | 6.26 | 206100 |
| v3: corrected confidence integer overflow | 0.979032 | 0.999503 | 0.959382 | 1 | 6.54 | 204980 |
| v5: competitor-mass confidence experiment | 0.978535 | 0.992811 | 0.964663 | 2 | 6.39 | 206384 |
| v6: quality rescoring with competitor-mass confidence | 0.978438 | 0.992487 | 0.964782 | 2 | 6.81 | 205772 |
| v7: quality rescoring with score-gap confidence | 0.978990 | 0.999015 | 0.959753 | 2 | 6.89 | 206228 |
| v8: exhaustive aligned 31-base evidence windows | 0.978990 | 0.999015 | 0.959753 | 2 | 6.24 | 205316 |
| v9: 14-base fallback | 0.979004 | 0.999032 | 0.959763 | 2 | 6.47 | 204984 |
| v10: larger input pipe buffer | 0.979004 | 0.999032 | 0.959763 | 2 | 4.36 | 205216 |
| v11: confidence scaling revision | 0.979021 | 0.998945 | 0.959877 | 6 | 4.25 | 205340 |
| v12: weaker fragment prior | 0.979072 | 0.999030 | 0.959895 | 3 | 4.31 | 205888 |
| Final source-only fresh build | 0.979072 | 0.999030 | 0.959895 | 3 | 4.04 | 205952 |

The v9 and v10 SAM files were byte-identical, isolating the pipe-buffer improvement. The normalized competitor-mass confidence experiment reduced best F1 and was removed. Quality rescoring had a small development tradeoff rather than a consistent gain by itself; it remains in the final candidate comparison. The final weaker fragment prior modestly improved measured F1 and reduced wrong high-confidence calls.

The final official scorer reported:

- F1: **0.9790717520501557**, at MAPQ threshold **3**.
- Precision: **0.9990303488662541**; recall: **0.959895**.
- Mapped fraction: **0.9999916666666666** (599,995 of 600,000).
- Proper pairs with both mates correct: **0.9708566666666667**.
- Wrong among reads with MAPQ >= 30: **0.0000035563079122516586** (two wrong reads).
- No excluded reads, duplicate records, unknown records, or integrity failure.
- Wall time: **4.04 seconds**; peak RSS: **205,952 KiB**, approximately **201.1 MiB**. The logged index-construction stage was **0.186426 seconds**.

The final bit-vector check passed all 20,000 comparisons. The reference-substring checks passed 200 CIGAR assertions and all 140 selected placement assertions. The edited-reference checks passed 200 CIGAR assertions and all 152 selected placement assertions. These assertion counts are not long-read accuracy estimates. AddressSanitizer and UndefinedBehaviorSanitizer reported no error on 10,000 supplied pairs. One-thread and eight-thread SAM output for the 10,000-pair smoke input was identical. Both technology dispatch smoke tests emitted 1,000 valid single-end records.

Real ONT and HiFi accuracy and end-to-end runtime were **not measured**, because no such read dataset was supplied. Hidden-genome performance and relative performance against the established tools were **not measured**, because only the yeast development inputs and this implementation were run. No claim of outperforming a measured competitor is made.

## Limits

The dense index uses memory proportional to reference length; the measured yeast RSS does not establish large-genome RSS. Reference coordinates are limited to 1 Gb including separators. The supported manifest contains exactly one sample/library row.

Occurrence caps, hit caps, candidate caps, and bounded chaining can lose placements in highly repetitive sequences. High divergence, low complexity, or clustered errors can leave insufficient seeds. The 31-base confidence gate is conservative: it requires evidence in exact runs of the chosen alignment and can miss evidence interrupted by the chosen indel representation. Its occurrence-list work limit may also suppress confidence. Quality weights, gap costs, fragment statistics, and MAPQ are heuristics, not calibrated probabilities or a donor-genome model.

Long-read ends are extrapolated from terminal anchors. Very large unsupported intervals use coarse CIGAR bridges. The mapper does not model complex rearrangements, RNA splicing, or split-read/supplementary alignments. An original donor read with a large structural difference may therefore receive an imperfect alignment or no mapping. Real long-read and hidden-set performance remain unmeasured, as stated above.
