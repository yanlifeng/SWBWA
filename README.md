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
./build.sh 8 EXEC_MODE=cgs_cross CPE_ALLOCATOR=pool
```

The first argument sets the number of build jobs. The two options select
node-wide BigShare execution and per-CPE memory pools. Omitting them
selects a single core group instead.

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

### Align reads on multiple nodes

Request one rank per node and all six core groups per rank. The executable,
relocation files, reference index, reads, and output directory must be
accessible to every node. This example uses four nodes:

```bash
bsub -I -b -q "${QUEUE:-q_share}" -N 4 -np 1 -cgsp 64 -mpecg 6 \
  -share_size 2000 -xmalloc -cross_size 42000 -cache_size 128 -priv_size 16 \
  ./SWBWA mem -o aligned.sam.gz ref.fa R1.fq.gz R2.fq.gz
```

## Common alignment options

| Option | Meaning |
| --- | --- |
| `-o FILE` | Output path, required for MPI. |
| `-I mean,sd,max,min` | Specify the paired-end insert-size distribution instead of estimating it per batch. |
| `-R STR` | Set the read group for aligned records. |
| `-v INT` | Set verbosity. Use `4` for detailed timing. |

When comparing paired-end alignments, use the same library parameters.
With automatic insert-size estimation, distributed gzip and plain input
can produce different batch boundaries and therefore different estimates.

## License and acknowledgments

SWBWA is based on [BWA](https://github.com/lh3/bwa) by Heng Li and other
contributors. See [COPYING](COPYING) for the GNU General Public License.

The gzip engine adapts [SWQC's codec](https://github.com/RabbitBio/SWQC/tree/0d1bcf130010ba8d243a787dc342e27458a9361c/codec)
under its [MIT license](src/gzip/LICENSE-SWQC). See the [codec notices](src/gzip/vendor/NOTICE)
for upstream revisions, Sunway adaptations, and the bundled rapidgzip and zlib components.
