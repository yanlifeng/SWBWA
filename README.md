# SWBWA

SWBWA is a short-read aligner based on BWA-MEM for Sunway SW26010-Pro
systems. It supports single-end and paired-end FASTQ, parallel gzip input
and output, and distributed alignment with MPI.

The node-wide build uses one MPI rank per node. All six core groups
(384 CPEs) share one reference index. Ranks claim work dynamically and
write one SAM file in input order, without a separate merge or sort.

## Build

Build on a Sunway system with GNU Make, Bash, Python 3, zlib, the Sunway
C/C++ toolchain (`mpicc`, `mpicxx`, `swreadelf`, `swobjcopy`), and an MPI
library supporting `MPI_THREAD_MULTIPLE`. The gzip decoder requires C++17.

```bash
git clone https://github.com/yanlifeng/SWBWA.git
cd SWBWA
./build.sh 8
```

The optional first argument sets the number of build jobs (default: 8).
The default build uses `-O3`, node-wide BigShare (`EXEC_MODE=cgs_cross`),
six MPEs and a two-level per-CPE allocator (`CPE_ALLOCATOR=pool`,
`CPE_LDM_MODE=3`). Use `make print-config` to inspect build settings.
For a single core group, build with `./build.sh 8 EXEC_MODE=single`
and use `./run.sh single`.

Use `build.sh` for the complete two-pass build. It determines the CPE
memory layout and generates the relocation files. Run from a directory
containing **`SWBWA`, `data.bin`, and `data.bin2` from the same build**.
No system-wide installation is required.

## Run

These examples use the node-wide build and the Sunway `bsub` scheduler.
Run them from the build directory. Set `QUEUE` to your site's queue name
if it differs from `q_share`.

### Index a reference

Build the index once, using a single process. Skip this step if you
already have a compatible BWA index.

```bash
./run.sh cgs_cross -- ./SWBWA index ref.fa
```

### Align reads on one node

```bash
# Single-end, uncompressed FASTQ to SAM
./run.sh cgs_cross -- ./SWBWA mem -o single.sam ref.fa reads.fq

# Paired-end, gzip FASTQ to compressed SAM
./run.sh cgs_cross -- ./SWBWA mem -o paired.sam.gz ref.fa R1.fq.gz R2.fq.gz
```

Use four-line FASTQ records with LF line endings. For paired reads, supply
two files in matching read order, both plain or both gzip. Plain paired
files must also have matching record byte layouts.

SWBWA detects gzip input from the file contents. The output name selects
the encoding independently: `.gz` produces standard gzip; otherwise SWBWA
writes plain SAM. The ordered writer emits alignment records without a SAM
header. Input order is not coordinate order.

To check a compressed result against a plain reference, compare the
decompressed SAM records in the same order.

### Align reads on multiple nodes

Request one rank per node and all six core groups per rank. The executable,
relocation files, reference index, reads, and output directory must be
accessible to every node. This example uses four nodes:

```bash
bsub -I -b -q "${QUEUE:-q_share}" -N 4 -np 1 -cgsp 64 -mpecg 6 \
  -share_size 2000 -xmalloc -cross_size 42000 -cache_size 128 -priv_size 16 \
  ./SWBWA mem -o aligned.sam.gz ref.fa R1.fq.gz R2.fq.gz
```

By default, MPI gzip decoding propagates DEFLATE history with a prefix
tree (`SWBWA_GZIP_PARALLEL_HISTORY=2`). With multiple ranks and dynamic
scheduling, `SWBWA_GZIP_DYNAMIC_TRANSFER=local` favors resident data for
the first round of claims in each window. Consumers fetch remote fragments
directly from decoder ranks. Later claims follow global chunk order.

Two gzip optimizations are enabled by default. Apply overrides on all ranks:

* `SWBWA_GZIP_CPE_DISPATCH=hybrid` lets the reader use available MPEs
  when alignment occupies the CPEs. In `cgs_cross`, the reader can also
  dispatch decoding directly to idle CPEs. Set it to `processor` to route
  decoding through the processor. Compression stays on the processor.
* `SWBWA_GZIP_PREFIX_AHEAD=1` reserves ordered MPI file offsets as soon as
  compressed chunk sizes are known, before the writer consumes the chunks.
  Set it to `0` for synchronous reservations. Disabling output preparation
  (`SWBWA_GZIP_PREPARE_OUTPUT=0`) also disables advance reservations.

### Plain SAM on HadaFS

On Sunway systems with the HadaFS client SDK, build with
`bash build.sh 8 HADA_IO=1`. Add `--hadafs GROUP` to `SWBWA mem` and
use absolute HadaFS paths for the existing index, FASTQ files and output.
HadaFS supports plain files only in this build. MPI supports split files,
one unordered file, or one input-ordered file (dynamic scheduling).

Each rank writes directly from the SAM ring using one writer per configured
MPE by default on HadaFS. For a shared output file, the rank reserves one
extent per chunk before splitting it among the writers. On a POSIX file
system this path is opt-in: use `--sam-writers 6` for the node-wide build.

## Common alignment options

| Option | Meaning |
| --- | --- |
| `-o FILE` | Output path, required for MPI. |
| `--sam-writers N` | Write plain SAM directly with 1 to `HOST_MPE_THREADS` writers per rank. |
| `-I mean,sd,max,min` | Specify the paired-end insert-size distribution instead of estimating it per batch. |
| `-R STR` | Set the read group for aligned records. |
| `-v INT` | Set verbosity. Use `4` for detailed timing. |

When comparing paired-end alignments, use the same library parameters.
With automatic insert-size estimation, distributed gzip and plain input
can produce different batch boundaries and therefore different estimates.
The default MPI build uses exact read ordinals. For plain single-end reads
or pairs with `-I`, the global dynamic scheduler probes only chunk boundaries
at startup. CPEs count records in buffered R1 slices during input and reuse
the same slices for formatting. Each chunk publishes its ending ordinal for
the next chunk, regardless of which rank claimed it. Static input and
independent ticket queues retain the distributed R1 pre-scan. Inferred insert
sizes require batch boundaries based on both mates. The gzip reader counts
records during decoding.

On a six-MPE node the online paired-end POSIX reader uses four helpers,
two per input, leaving the dispatch MPE free of blocking reads. Set
`SWBWA_INPUT_READERS` to override the reader count (`0` for serial fread,
`1` to `6` for positioned reads, up to the configured MPE count).

Use `[SWBWA alignment] wall_s` for elapsed time. It starts after the reference
index is ready, before the first FASTQ probe, and includes input setup, the
pipeline, output validation and file close. It excludes rank reports and MPI
finalization. MPI reports the longest complete interval across ranks, not a
sum of phase maxima. `plain_setup_max_s` is part of `setup_max_s`; the older
pipeline timer excludes setup and finalization. With `-v 4`, the dynamic
plain reader reports either boundary probes (`boundaries_s`) or a pre-scan
(`index_s`). Stage 1 includes the CPE count and ordinal handoff on the CPE
owner thread. These can overlap the reader's next I/O, so its accumulated
work time is not a critical-path duration.

With `HOST_MALLOC_STATS=1`, the allocator reports tracked heap demand,
not RSS. Where available, `VmHWM` and `VmRSS` report peak and current
resident memory **per process**. The sum of per-process peaks is not a
measurement of simultaneous peak node memory.

## License and acknowledgments

SWBWA is based on [BWA](https://github.com/lh3/bwa) by Heng Li and other
contributors. See [COPYING](COPYING) for the GNU General Public License.

The gzip engine adapts [SWQC's codec](https://github.com/RabbitBio/SWQC/tree/0d1bcf130010ba8d243a787dc342e27458a9361c/codec)
under its [MIT license](src/gzip/LICENSE-SWQC). See the [codec notices](src/gzip/vendor/NOTICE)
for upstream revisions, Sunway adaptations, and the bundled rapidgzip and zlib components.
