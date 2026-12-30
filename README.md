# SWBWA

SWBWA is a high-accuracy, high-performance short-read aligner optimized for the next-generation Sunway platform and based on BWA-MEM.

## Features

- A parallel framework redesigned for Sunway's heterogeneous architecture, with software prefetching and memory-access optimizations for bigshare mode.
- Up to **330x** speedup over the unoptimized single-threaded version, and **1.2-1.4x** faster than [bwamem](https://github.com/lh3/bwa) on a dual-socket 48-core x86 server, with nearly identical results.

## Directory layout

- `src/host/`: MPE C/C++ source code, including the alignment pipeline, MPI input/output, and host-side helpers.
- `src/slave/`: CPE source code and headers used only by the slave side.
- `src/gzip/`: index-free gzip decoding, FASTQ batching and third-party codec notices.
- `include/`: public headers, configuration headers, and the generated CPE layout header.
- `tools/`: scripts for extracting addresses and TLS information during cross-segment builds.
- `tests/`: MPI/RMA and runtime diagnostic programs excluded from the default build.
- `scripts/`: correctness checks, performance tests, and result-analysis scripts.
- `correctness_results/`: run logs, correctness results, and experiment notes.

### Maintained code paths

The executable and command-line help use `SWBWA`; the host archive is
`libswbwa.a`. There is one CLI entry point, `src/host/main.c`. Unused duplicate
CPE CLI/examples, the optional upstream `bwakit` package, allocator file dumps
and embedded BWT microbenchmarks have been removed.

CPE work scheduling uses the shared atomic read/pair counter. The unsuccessful
pool address-index, multi-queue, ticket-leasing and dispatcher backoff/barrier
experiments are removed; their old build overrides now fail explicitly.
Always-disabled packed-int8, batched second-pass SMEM and legacy worker LDM
implementations are also removed. Software prefetch and dynamic CPE scheduling
remain enabled without redundant switches.

Keep correctness checks in `tests/` and experiment drivers in `scripts/`.
Production bounds/ownership checks, full-SAM fingerprints and opt-in `-v 4`
timing remain available. Existing kernel/LDM choices and six-MPE defaults are
unchanged. The internal inherited `bwa_*`/`mem_*` interfaces and source license
notices are retained; see [attribution](NOTICE.md).

## Build

SWBWA supports only the next-generation Sunway platform.

### Dependencies

- `sw9gcc` (7.1.0 or newer)
- `zlib`

### Compilation

```bash
git clone https://github.com/RabbitBio/SWBWA.git
cd SWBWA
make -j4
```

### Build configuration

The default build uses single-CG execution, CPE FASTQ formatting, the system CPE allocator, dynamic MPI input, and unordered single-file MPI output:

```bash
make print-config
```

FASTQ formatting is always performed on the CPEs; there is no separate formatting-mode switch.

The supported build variables are:

| Variable | Values | Default |
| --- | --- | --- |
| `EXEC_MODE` | `single`, `cgs`, `cgs_cross` | `single` |
| `CPE_ALLOCATOR` | `system`, `pool` | `system` |
| `HOST_MALLOC_WRAPPER` | `0`, `1` | `1` |
| `HOST_MALLOC_STATS` | `0`, `1` | `0` |
| `HOST_MPE_THREADS` | `1`, `6` (full-chip process only) | `1` for `single` and `cgs+system`; `6` for `cgs+pool` and `cgs_cross` |
| `CPE_KERNEL_OPT` | `0`, `1` | `1` |
| `CPE_LDM_MODE` | `0` off, `1` legacy pool, `2` manual, `3` unified pool | `3` for `cgs_cross + pool` with or without MPI, otherwise `2` |
| `OUTPUT_SINK` | `file`, `hash` | `file` |
| `CPE_DISCARD_DIGEST` | `0`, `1` | `0` |
| `USE_MPI` | `0`, `1` | `1` |
| `GZIP_INPUT` | `0`, `1` | `1` |
| `GZIP_OUTPUT` | `0`, `1` | `1`; `.gz` names select parallel CPE compression |
| `HADA_IO` | `0`, `1` | `0`; enable [runtime HADA selection](docs/HADA_IO.md) for non-MPI runs |
| `MPI_INPUT_MODE` | `static`, `dynamic` | `dynamic` with MPI |
| `OUTPUT_MODE` | `split`, `single_unordered`, `single_ordered`, `discard` | MPI dynamic: `single_ordered`; MPI static: `single_unordered`; non-MPI: `split` |
| `MPI_EXACT_READ_INDEX` | `0`, `1` | `1` (exact global read ordinals) |
| `MPI_TAIL_PERCENT` | `auto`, `0..100` | `auto` |
| `KSW_U8_MODE` | `int32_16`, `float16_16`, `float16_32` | `int32_16` |
| `KSW_I16_MODE` | `scalar_8`, `int32_8` | `int32_8` |
| `MATESW_DUAL_FORWARD` | `0`, `1` | `1` |
| `CPE_PROFILE` | `0`, `1` | `0` |
| `CPE_PROFILE_CG` | `0..5` | `0` for `single`; `5` otherwise |
| `OUTPUT_RMA_ONLY` | `0`, `1` (MPI single-file profiling only) | `0` |
| `DISCARD_HASH_BYTES` | nonnegative byte count; `0` hashes complete blobs | `0` |

For a separate allocation-profiling build, enable `HOST_MALLOC_STATS=1`.
In `[SWBWA heap]` lines marked `metric=live_requests`, `host_peak` counts
outstanding host requests in bytes, excluding the CPE pool reservation.
Both CPE allocators count requested bytes until free, including spills to the
system heap. Neither pool capacity (`pool_backing`) nor carved space
(`pool_used`) is added to the payload. For one rank, the simultaneous peak
lies between `max(host_peak, joint_observed)` and `host_peak + cpe_upper`:
the former uses phase-boundary samples and the latter sums independent peaks.
This is tracked heap demand, not RSS. It excludes stacks, LDM, unwrapped
libraries and allocator overhead. Profiling adds per-slot bookkeeping to
the pool and changes allocation cost; disable it when measuring performance.
Set `SWBWA_HEAP_TRACE=1` to trace host changes of at least 64 KiB since the last
event on a node-local monotonic clock. Merge co-located ranks by timestamp, not
by adding rank peaks. For MPI set `SWBWA_RANK_REPORT_PREFIX` to a fresh prefix;
each rank opens its own `.heapNNNNNN.log` to avoid interleaving. Check
`errors`, `unmatched` and `dropped` before use.

`CPE_ALLOCATOR=pool` reserves 12 MiB per CPE with `mem -I` and 24 MiB
without it (4.5 or 9 GiB for 384 CPEs). PE insert inference retains candidates
between two CPE passes. The reservation is in main memory, not on-chip LDM.
Use `-v 4` to inspect the per-batch `[CPE pool]` high-water mark.
`EXTRA_CPPFLAGS=-DSWBWA_CPE_POOL_BYTES_PER_CPE=...` (bytes) overrides both defaults.

`float16_32` is experimental and is not SAM-equivalent to the default integer
kernel. `CPE_PROFILE=1` needs an installed LWPF3 library (`LWPF3_DIR`); profiling
and detailed runtime diagnostics are disabled unless explicitly requested.

`MPI_INPUT_MODE` and `MPI_EXACT_READ_INDEX` are only effective when `USE_MPI=1`. `OUTPUT_MODE=discard` is also supported without MPI; non-MPI `split` retains the ordinary single-file writer. `single_unordered` requires MPI.

The default build uses MPI dynamic input and ordered single-file output, with
both gzip codecs enabled. Input is detected by gzip magic bytes, independently
of the filename; an output path ending in `.gz` selects gzip, otherwise plain
SAM is written. All four plain/gzip input-output combinations use the same
executable. Disk writes remain enabled by default.
Selecting `MPI_INPUT_MODE=static` defaults to `single_unordered` for compatibility
with plain FASTQ. Static gzip input can explicitly select `OUTPUT_MODE=single_ordered`.

On Sunway, startup sets the process-local `SWCH_HANG_WHEN_ERROR=0` before
`MPI_Init_thread`, overriding inherited debug-hang settings so fatal
`MPI_Abort` calls terminate the job instead of spinning in `MPID_Abort`.
The system MPI configuration is untouched. Metadata and CRC checks remain
enabled, and a failed run is never reported as successful.

### Gzip input

Ordinary gzip FASTQ input is detected by its magic bytes. For parallel decoding:

```bash
bash build.sh 6 EXEC_MODE=cgs_cross CPE_ALLOCATOR=pool USE_MPI=0 GZIP_INPUT=1
# Submit the executable with the same full-chip resource settings as plain FASTQ.
./SWBWA mem -t 1 -1 -I 170,80,500,1 -o output.sam reference.fa reads_1.fastq.gz reads_2.fastq.gz
```

The default `SWBWA_GZIP_READER=rapid` uses the CPEs without a prebuilt index or
a preliminary full serial decompression. Set `SWBWA_GZIP_READER=zlib` for a
serial MPE decoder control. Except for non-MPI PE insert inference (see below),
`-K` sizes decoded FASTQ batches per CG;
the compressed discovery interval is separate. Decoding and alignment share
the CPE runtime and cannot execute simultaneously. Their queue wait is
reported separately. All existing SAM generation/output paths are retained.

Parallel decoding uses the selected CPE runtime (`single`, `cgs`, or
`cgs_cross`). Inputs must be four-line, LF-terminated FASTQ.
In the non-MPI path, both PE inputs must have compatible decoded record layouts at CPE partition
boundaries; incompatible layouts are rejected. Mixed plain/gzip mates and
interleaved `-p` gzip input are not supported. See [codec details](src/gzip/README.md)
and [codec regression tests](tests/test_gzip_input.py).

Experimental MPI gzip input uses the same CPE decoder on every rank:

```bash
bash build.sh 6 EXEC_MODE=cgs_cross CPE_ALLOCATOR=pool USE_MPI=1 \
    MPI_INPUT_MODE=dynamic OUTPUT_MODE=split GZIP_INPUT=1 CPE_LDM_MODE=2
```

Use one full-chip rank per node for `cgs` / `cgs_cross`. For six ranks per
node, build with `EXEC_MODE=single CPE_ALLOCATOR=system` and allocate one
CG per rank. MPI gzip requires the `rapid` backend and
supports `split`, `single_unordered`, `single_ordered` and `discard`.
Ranks cooperatively decode the compressed stream and redistribute complete
records into ordinal-based chunks. They do not gather the full FASTQ at rank 0
or build a preliminary index. Exact read indices are accumulated online,
regardless of `MPI_EXACT_READ_INDEX`. The record count per chunk is estimated
from the first decoded data and `-K`. The direct/local paths can split the last unpublished chunks at EOF.
`MPI_INPUT_MODE=static` assigns chunks round-robin. `dynamic` stages a bounded
window of decoded chunks and uses monotonic RMA tickets to distribute alignment
work independently of the decoding owner. Ticketed ready data is packed into an
ordinary MPI window; local ticketed claims copy it, while remote claims fetch
FASTQ buffers and partition metadata using RMA.
`SWBWA_GZIP_READY_CHUNKS=1..16` controls the staged chunks per rank (default 4).
Refills are collective. Decoding may overlap prior pipeline work by default;
`SWBWA_GZIP_DECODE_DRAIN=1` optionally waits for outstanding local output before
a decoder advance. The first chunk per rank transfers
locally without repacking, and ticketed payloads reuse their MPI window. There
is no per-chunk collective in the claim path. Larger windows use more memory and
may reduce window-tail imbalance. This is dynamic scheduling of decoded data,
not independent arbitrary-offset access to compressed bytes.

For dynamic multi-rank input, `SWBWA_GZIP_DYNAMIC_TRANSFER=local` instead keeps
FASTQ fragments at their decoding ranks and lets the consumer fetch them directly,
avoiding intermediate chunk-owner redistribution. It locality-matches the first
task per rank; subsequent tasks use increasing RMA tickets. `direct` omits the
locality matching, and `staged` remains the default legacy path. A tested combination is:

```bash
export SWBWA_GZIP_DYNAMIC_TRANSFER=local
export SWBWA_GZIP_EARLY_FIRST=1
export SWBWA_GZIP_PARALLEL_HISTORY=2
```

Early-first publishes the first task wave before preparing the dynamic suffix.
History mode 2 uses tree propagation; modes 0 (default) and 1 retain serial and
linear-parallel controls. Direct-source modes require `SWBWA_GZIP_PREPARE_AHEAD=0`
(the default). They retain collective refills, local buffer copies, and the same
decoder; they do not provide independently seekable gzip blocks or unconditional
speedups. See [direct-source scheduling](src/gzip/README.md#direct-source-scheduling).

Gzip `single_ordered` uses an online RMA prefix and validates the exact chunk
count after EOF; it also supports `MPI_INPUT_MODE=static`. For no-file tests,
use `OUTPUT_RMA_ONLY=1`; set `SWBWA_OUTPUT_SAMPLE_READS=0` for full packed-SAM
hashes and per-chunk CRC32 instead of the default 100-read sample.
The MPI Reader reuses CPE-produced page newline counts rather than scanning
and parsing every record on the MPE. Byte-based R1 partitions and independently
corrected R2 boundaries refer to the same record ordinals; unequal mate byte
layouts are supported. Full record/name validation happens in the CPE formatter.
Local destinations bypass MPI self-packing; necessary large copies use the MPE
helper pool. Logs distinguish local Reader work from MPI and codec-runtime waits.
See [MPI protocol and limits](src/gzip/README.md#mpi-input).

`CPE_LDM_MODE` controls explicit private-object placement, not runtime cache,
stack, SIMD or algorithm choices. Mode 0 disables both automatic and manual
LDM allocation. Mode 1 disables manual placement and routes wrapped allocation
through the existing 32 KiB lifetime/access-tier pool, with cross-segment heap
fallback. SAM and public/cached query profiles stay on the heap. Mode 2 disables
the new pool and retains the validated manual workspace/phase-reuse paths.
Mode 3 is the unified pool (policy B): existing scratch reuse, audited small
heap objects and compact allocator indices share a 56 KiB payload within a
72 KiB tracked budget, including metadata. Modes 1/2 retain their 40 KiB budget.
Policy B is built in; no environment setup or training is needed. The optional
offline selector (C) is retained in `tools/ldm_policy.py`, not enabled at startup.
The old Makefile options
`CPE_LDM_ALLOC`, `CPE_MANUAL_LDM`, `CPE_LDM_BYTES` and `LDM_SCRATCH_BUDGET`
now fail explicitly instead of silently mixing policies.
See [LDM configuration](docs/LDM_ALLOCATOR.md) for ownership and safety limits.

```bash
# Select 0/1/2/3; cross mode always requires the complete two-pass build.
bash build.sh 8 EXEC_MODE=cgs_cross CPE_ALLOCATOR=pool USE_MPI=0
```

For exact ordered validation without writing a SAM, build non-MPI
`OUTPUT_MODE=split` and run with `SWBWA_OUTPUT_MD5=1`. This consumes every output
byte, removes only the leading SAM header and reports MD5, bytes and record
count on successful close. It does not sort and creates no output file.
It cannot be combined with MPI, discard or output-RMA-only benchmarking.
See [streaming validation](docs/SAM_STREAM_MD5.md).

For PE without `-I`, set the same `-K` on both programs (e.g. `-K 10000000`).
It counts sequence bases across both mates, not FASTQ bytes per CG. A batch
includes the pair that reaches the threshold. Without `-K`, the threshold is
10 million bases times `-t`. Insert statistics are inferred once per batch.
This applies to plain input and to non-MPI gzip. MPI gzip retains its decoded
byte target and estimates a record count; its inferred PE batches can differ.
Plain PE retains the requirement that mate files have matching byte layouts.
Reduce `-K` if a batch exceeds the CPE formatting or read-count limits.

For non-MPI plain PE without `-I`, thresholds of at least 1,048,576 bases
decouple reads from alignment batches. The reader aligns byte blocks to record
boundaries. During formatting, CPEs count bases across both mates. The processor
uses these subtotals to find the partition containing the cutoff and checks
individual lengths only there. Batches spanning blocks copy descriptors, not
sequences or qualities. Stage 2 includes `PE physical formatting and batch assembly`;
waiting for input is reported separately. Smaller thresholds retain reader-side batching.

SE needs no matching `-K`. For plain MPI SE and inferred PE, the reader
automatically indexes global read ordinals before alignment. For inferred PE
it scans both mates; static ranges and dynamic tickets preserve whole batches,
even in the tail. This adds startup I/O. For PE with a fixed `-I`, `-K`
still sizes FASTQ bytes per CG. By default (`MPI_EXACT_READ_INDEX=1`), rank 0
scans R1 to build exact record prefixes before the pipeline timer starts.
This increases startup I/O. Setting `MPI_EXACT_READ_INDEX=0` skips that scan
and seeds tie-breaking with byte offsets instead. Ordered output preserves
input order in both modes, but the selected alignments can differ. Keep the
default for SAM comparisons and match the other alignment settings. MPI gzip
always accumulates exact global read IDs online while decoding, independently
of this flag, without an extra full-file scan.

Dynamic MPI input defaults to `MPI_TAIL_PERCENT=auto`. A single rank never
splits the tail. With P ranks and N nominal chunks, halve the target size for
the last min(P, ceil(N/10)) chunks. Plain ranges use R1 bytes; gzip
(`SWBWA_GZIP_DYNAMIC_TRANSFER=local` or `direct`) uses complete records and
only splits unpublished chunks in the final window. Static, staged gzip and
exact inferred-PE batches keep their existing boundaries.
For plain byte ranges in auto mode with multiple ranks, the first P nominal
chunks are also halved when the width is even and more than 2P full-size
chunks precede the tail. This shortens the initial input wait without
changing the remaining byte ranges.
`SWBWA_MPI_TAIL_PERCENT=0` disables refinement at runtime. A positive value
selects the legacy plain-only percentage policy (quarter chunks, then quarter
again for the last two waves unless `SWBWA_MPI_FINE_TAIL_WAVES=0`).

All `single_ordered` writers use one two-word RMA cursor (next chunk ID and byte offset). Each owner completes its byte update before handing off the ID. Waiting writers pace polling by ID distance; rank 0 batches MPI progress. `SWBWA_ORDERED_POLL_US=0` selects yield-only polling and single probes. The final chunk count and byte extent are checked for both input formats.

For multi-rank ordered plain output, a helper reserves the offset while the
writer packs the chunk. The writer waits for the offset before writing.
`SWBWA_PLAIN_PREFIX_AHEAD=0` restores synchronous reservation. RMA-only runs
remain synchronous. The reported reservation time overlaps packing; only
`writer_wait_s` counts the residual wait at that handoff.

In adaptive mode, rank 0 normally issues `b=min(2P,128)` probes per batch
for P ranks. During input, `SWBWA_ORDERED_EXTRA_PROBES` limits extra
probes between timed pauses for short writer stalls. The default (`auto`)
allows up to `2P-b` extra probes. A nonnegative integer can lower this limit;
zero disables the input-phase boost. When P exceeds b and boosting is
enabled, repeated local prefix misses lasting at least one hint window
(128 ms) switch rank 0 to yielding without timed pauses. The switch
expires 128 ms after the last hint. After Reader EOF, if P exceeds b,
rank 0 yields between batches without a timed pause until progress stops:
other ranks may still need the ordered cursor after rank 0 finishes locally.
Fixed polling, single-rank runs and non-root ranks are unaffected.
With `-v 4`, the extra probe cap and peak are per interval; budget and calls
are cumulative transient grants and actual extra probes. Sustained yields
count batches outside this budget during input. Drain wall time spans local
EOF to pipeline return (including overlapping work); cleanup is separate. Use the
same setting across layouts and label non-default ablations separately.

`OUTPUT_MODE=discard` is a profiling mode: it creates no SAM file. By default it hashes each non-empty SAM blob submitted through the output interface and prints per-rank order-independent sum and XOR fingerprints. Set `SWBWA_DISCARD_HASH=0` only when measuring hash overhead itself.

For a storage-free measurement, keep the normal output mode and build with
`OUTPUT_SINK=hash`. Use `-o out.sam` or `-o out.sam.gz`. This keeps packing,
compression and MPI offset allocation, but never opens the output file. The
writer hashes all final bytes in rank submission order (CRC32). At `-v 4`,
single-file MPI also reports the CRC of each extent; combine in offset order,
not rank order, for a file checksum. The regular chunk path additionally hashes
the uncompressed SAM per read for comparison across layouts. Hashing costs are
included in the pipeline. This is not disk throughput. Do not combine this
sink with discard, RMA-only, streaming MD5 or the CPE digest shortcut.
The input queue defaults to 8 chunks (`SWBWA_INPUT_QUEUE_CHUNKS=1..8`).

The opt-in discard shortcut `CPE_DISCARD_DIGEST=1` moves hashing to the CPE copy worker
in stage 2 part 5 and replaces the final SAM copy with per-read digest metadata
for overall discard throughput.
Keep part 3, part 5, and stage 3 separate when reporting this change.

The enabled path requires `EXEC_MODE=cgs_cross CPE_ALLOCATOR=pool USE_MPI=0`
and `OUTPUT_MODE=discard DISCARD_HASH_BYTES=0`. It fingerprints every **generated SAM blob byte**
except the terminating NUL, preserving per-read/mate boundaries and
`calls/bytes/sum/xor` semantics. It does **not** execute or validate the skipped
final SAM copy; the log identifies `hash_scope=generated_sam final_sam_copy=0`.
Normal SAM output modes are unchanged. `SWBWA_DISCARD_HASH=0` also disables
CPE hashing, retaining calls/bytes but not FULL correctness evidence.
Set the Make variable `CPE_DISCARD_DIGEST`, not a duplicate definition in
`EXTRA_CPPFLAGS`, and repeat the complete two-pass build after changing it.

Core-only example for single-process, six-CG stage 2 measurements and FULL
final-copy validation (explicit `CPE_DISCARD_DIGEST=0`):

```bash
./build.sh 6 EXEC_MODE=cgs_cross CPE_ALLOCATOR=pool USE_MPI=0 \
    OUTPUT_MODE=discard DISCARD_HASH_BYTES=0 CPE_DISCARD_DIGEST=0 CPE_PROFILE=0
SWBWA_DISCARD_HASH=1 bsub -I -b -q q_share -n 1 -cgsp 64 -mpecg 6 \
    -share_size 2000 -xmalloc -cross_size 42000 -cache_size 128 -priv_size 16 \
    ./SWBWA mem -v 4 -t 1 -1 -I 170,80,500,1 -o ignored.sam \
    ref.fa read1.fq read2.fq
```

`-1` runs the three stages serially. Compare stage 2 and its CPE part 3
separately from input and discard-hashing time. Validate all four output
fields (`calls`, `bytes`, `sum`, `xor`) against the same-input baseline, with
`enabled=1 hash_prefix_bytes=0`; a prefix-only or disabled hash is not a
full-output correctness check. These fingerprints are order-independent
regression checks, not a proof of equality or a replacement for SAM MD5.

For the discard-throughput shortcut, rebuild with the following
command and use the same run command above. FULL checking covers generated SAM
(`hash_scope=generated_sam`), not the skipped final copy.

```bash
./build.sh 6 EXEC_MODE=cgs_cross CPE_ALLOCATOR=pool USE_MPI=0 \
    OUTPUT_MODE=discard DISCARD_HASH_BYTES=0 CPE_DISCARD_DIGEST=1 CPE_PROFILE=0
```

### Parallel Gzip SAM Output

With the default `GZIP_OUTPUT=1`, `-o output.sam.gz` produces an ordinary gzip
file in all three file-output modes: `split`, `single_unordered`, and
`single_ordered`. Non-MPI `split` produces one input-ordered file; MPI split names
are `output.rank000000.sam.gz`. Compression is independent of gzip input.

The engine directly reads existing SAM fragments on 64 or 384 CPEs, then writes
compressed members with scatter/gather I/O. Six-MPE builds prepare descriptor
metadata with their bound helpers. No whole-SAM packing copy is added on the MPE.
Ordered MPI output assigns file positions by chunk ID using compressed lengths;
it does not gather compressed payloads at rank 0. Standard gzip member CRCs and
length trailers are included, without private metadata or a sidecar index.

`SWBWA_GZIP_LEVEL=1..9` defaults to 1. `SWBWA_GZIP_BLOCK_KIB=0` automatically
sizes tasks for the configured CPE count; `1..4096` selects a fixed member size.
Six-MPE builds can also use the helper pool for parallel positioned writes with
`SWBWA_GZIP_PARALLEL_WRITE=1`. It defaults off: concurrency is not necessarily
faster on a bandwidth-limited shared filesystem. Descriptor preparation still
uses all configured MPE helpers.
By default, the processor compresses batches after alignment and before the
writer queue, allowing compressed writes to overlap subsequent work.
`SWBWA_GZIP_PREPARE_OUTPUT=0` restores writer-requested compression for comparison.
Prepared results have five independent reusable buffer slots;
their memory use grows with the largest batches. Preparation is timed separately
between Stages 2 and 3, not counted as an alignment speedup.
Do not combine `.gz` with `OUTPUT_MODE=discard` or `SWBWA_OUTPUT_MD5=1`.
`OUTPUT_RMA_ONLY=1` may be used to profile compression and compressed reservations
without physical writes. See [the engine contract](src/gzip/README.md#parallel-sam-compression).

### Chunk Output And Six-MPE Helpers

The MPI `single_unordered` alignment writer reserves one contiguous RMA extent
per nonempty input chunk. It preserves read/SAM order inside that chunk and
never combines adjacent input chunks. Global completion order remains unordered;
use `single_ordered` below when input order is required. The packing allocation grows
to the largest output chunk; 64 MiB is its initial capacity, not a hard limit.

`single` and native BigShare (`cgs+system`) default to `HOST_MPE_THREADS=1`.
`cgs+pool` and `cgs_cross` default to `6`, enabling five additional bound MPE
helpers for SAM lengths, slice assignment, and packing. Full-chip builds
accept an explicit `HOST_MPE_THREADS=1` or `6` regardless of MPI mode.
Six threads require one full-chip process owning all six CGs, not six independent
single-CG ranks per node. Helpers do not call MPI or athread. See
[the chunk output contract and tests](tests/CHUNK_OUTPUT.md).

Six-MPE builds default to six positioned `pread` readers; one-MPE builds retain
serial `fread`. The runtime setting `SWBWA_INPUT_READERS=0` explicitly selects
`fread`, while `1..6` selects `pread` and its reader count, limited by the build's
`HOST_MPE_THREADS`. It partitions raw bytes within a chunk,
without changing chunk boundaries or read order. `-v 4` adds reader CPU/fault
accounting. Tests cover single-node serialized/pipelined execution and multi-node
pipelined execution. Benefits depend on the filesystem and computation overlap,
so retain the runtime override for controlled comparisons. See the
[input tests](tests/README.md#chunk-output-and-mpe-helpers).

For non-MPI plain SAM files, `mem --sam-writers N` writes directly from the
ordered SAM ring with up to `HOST_MPE_THREADS` writers. It works on POSIX
without the vendor SDK. A build with `HADA_IO=1 USE_MPI=0` also accepts
`--hadafs GROUP` for the index, FASTQ and SAM. See [examples and limits](docs/HADA_IO.md).

Dynamic MPI input has an experimental runtime option,
`SWBWA_MPI_TICKET_MODE=distributed|global`. The default `distributed` keeps
the original queues. `global` uses rank 0's counter, reducing exhaustion scans
but potentially increasing contention there. Chunk boundaries, IDs and exact
read indices are unchanged. All ranks must agree. Compare both execution
configurations with the same policy rather than attributing a policy difference
to full-chip sharing. Regression tests are in `tests/test_fastq_scheduler.py`.

```bash
./build.sh 8 EXEC_MODE=cgs_cross CPE_ALLOCATOR=pool USE_MPI=1 \
    MPI_INPUT_MODE=dynamic OUTPUT_MODE=single_unordered HOST_MPE_THREADS=6
```

### Exact CPE Kernel Optimizations

`CPE_KERNEL_OPT=1` groups the following changes without changing SIMD lane
counts, scoring, lazy-F termination, tie comparisons, or read scheduling:

- Reuse the completed SMEM collection's 16 KiB LDM scratch for chain seeds.
- Place extension EH/QP scratch in LDM when its combined size is at most
  4096 bytes; retain the existing reusable heap scratch as fallback.
- Build the five-symbol extension query profile with shared query loads.
- Fuse integer SIMD gap clamps and use predicate-based XOR selection.
- Reuse MPE SAM pointer/length scratch and leave terminators to the CPE copy.

`CPE_KERNEL_OPT` itself does not increase the tracked LDM budget; the selected
LDM mode determines that budget. This switch does not
enable experimental FP16 lane layouts. Use `CPE_KERNEL_OPT=0` for the kernel
control build and always repeat the complete `build.sh` workflow for cross
execution. The single-process discard writer and batch-level output timing
are independent of this switch.

Portable differential checks use compiler-vector adapters and sanitizers;
they supplement, but do not replace, full Sunway output validation:

```bash
bash tests/run_host_checks.sh
bash tests/run_cpe_kernel_checks.sh
```

For example:

```bash
make clean
make -j4 EXEC_MODE=cgs CPE_ALLOCATOR=system
```

Run `make clean` before changing build modes because Make does not track compiler-flag changes in existing object files.

After source changes, regenerate the linked CPE layout and relocation data for cross-segment execution:

```bash
./build.sh 8 EXEC_MODE=cgs_cross CPE_ALLOCATOR=system
```

The first argument to `build.sh` is the number of parallel compilation jobs; subsequent arguments are passed directly as Make variables. The script performs the placeholder build, extracts ELF segment addresses, generates the layout header, performs the second build, and generates cross-segment relocation data.

Common configuration examples:

```bash
./build.sh 8 EXEC_MODE=single CPE_ALLOCATOR=system USE_MPI=0
./build.sh 8 EXEC_MODE=cgs CPE_ALLOCATOR=pool USE_MPI=0
./build.sh 8 EXEC_MODE=cgs_cross CPE_ALLOCATOR=pool USE_MPI=0
./build.sh 8 EXEC_MODE=cgs_cross CPE_ALLOCATOR=pool USE_MPI=1 \
    MPI_INPUT_MODE=dynamic OUTPUT_MODE=single_unordered
```

## Basic usage

### Index the reference

SWBWA is compatible with index files generated by [bwamem](https://github.com/lh3/bwa).

```bash
./SWBWA index ref.fa
```

### Align reads

Single-end reads:

```bash
./SWBWA mem ref.fa reads.fq -o aln.sam
```

Paired-end reads:

```bash
./SWBWA mem ref.fa read1.fq read2.fq -o aln.sam
```

In an MPI job, each rank reads its own FASTQ range; rank 0 does not load the entire input into memory:

```bash
bsub -I -b -q q_share -N 1 -np 6 -cgsp 64 \
  -share_size 12000 -cache_size 128 -priv_size 16 \
  ./SWBWA mem -t 1 -1 -K 5000000 -o out.sam \
  ref.fa read1.fq read2.fq
```

`OUTPUT_MODE=split` creates one output file per rank. `single_unordered` uses MPI RMA to atomically reserve ranges in one output file, but does not guarantee record order. `discard` writes no SAM and is useful for measuring stage 2 performance.

For plain FASTQ, the default MPI dynamic writer, `OUTPUT_MODE=single_ordered`, requires dynamic input and preserves
FASTQ chunk/read order without sorting. It uses global monotonic input tickets
(automatically selected; an explicit `SWBWA_MPI_TICKET_MODE=distributed` is rejected),
then propagates 64-bit output prefixes through RMA. Each rank keeps and writes
its own SAM payload with `pwrite`; there is no master payload gather or per-chunk
collective barrier. It writes no SAM header. `OUTPUT_RMA_ONLY=1` can omit only
the disk writes while retaining ordering and prefix dependencies. This is a
different workload from unordered output, not a claimed speedup of it.
See [the ordered-output tests and limitations](tests/ORDERED_OUTPUT.md).

The unified run entry point only submits jobs; it does not rebuild the program:

```bash
./run.sh single -- ./SWBWA mem -t 1 -o out.sam ref.fa reads.fq
./run.sh cgs_cross -- ./SWBWA mem -t 1 -o out.sam ref.fa reads.fq
./run.sh mpi --nodes 1 --ranks 6 -- \
  ./SWBWA mem -t 1 -K 5000000 -o out.sam ref.fa reads.fq
```

See [`scripts/README.md`](scripts/README.md) and [`correctness_results/README.md`](correctness_results/README.md) for testing scripts and result-directory conventions.

## Getting help

```bash
./SWBWA mem
```

This command displays the complete parameter reference.
