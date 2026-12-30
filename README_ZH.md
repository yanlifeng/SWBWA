# SWBWA 中文说明

SWBWA 是面向新一代神威平台优化的高精度、高性能短序列比对软件，基于 BWA-MEM 实现。

## 项目特点

- 面向神威异构架构重新设计并行框架，在大共享模式下使用软件预取和访存优化。
- 在双路 48 核 x86 服务器上，相比未优化的单线程版本最高可获得 **330 倍**加速；相比 [bwamem](https://github.com/lh3/bwa) 可获得 **1.2–1.4 倍**加速，结果基本一致。

## 目录结构

- `src/host/`：主核 C/C++ 源代码，包括比对流程、MPI 输入输出和主核辅助模块。
- `src/slave/`：从核 CPE 源代码和从核专用头文件。
- `src/gzip/`：无预建索引的 gzip 解码、FASTQ 分批适配和第三方许可说明。
- `include/`：公共头文件、配置头文件和生成的 CPE 布局头文件。
- `tools/`：交叉段构建所需的地址和 TLS 信息提取脚本。
- `tests/`：不参与默认构建的 MPI/RMA 和运行时诊断程序。
- `scripts/`：正确性检查、性能测试和结果分析脚本。
- `correctness_results/`：运行日志、正确性结果和测试说明。

### 维护范围

程序与命令行帮助统一使用 `SWBWA`，主核库为 `libswbwa.a`，CLI 入口只有
`src/host/main.c`。删除未使用的从核 CLI/示例、上游可选 `bwakit` 工具包、
从核 allocator 单独写统计文件的旧代码和内嵌 BWT 微基准。

CPE 使用共享原子计数器，逐 read/pair 领取任务。无稳定收益的 pool 地址索引、
多队列、批量领任务、dispatcher backoff/barrier 实验已删除，旧实验编译参数
会明确报错。始终关闭的 packed-int8、SMEM 第二遍批量实现和旧 worker LDM 分支
也已移除；软件预取、CPE 动态调度直接保留启用路径，不再设置冗余开关。

独立正确性测试保留在 `tests/`，实验脚本保留在 `scripts/`。生产路径的边界/
所有权检查、完整 SAM 指纹以及 `-v 4` 性能诊断继续保留。现有 kernel/LDM 选项
和六主核默认配置不变。内部继承的 `bwa_*` / `mem_*` 接口不机械改名，源文件
版权和许可证声明保留，来源说明见 [NOTICE.md](NOTICE.md)。

## 构建

SWBWA 仅支持新一代神威平台。

### 依赖

- `sw9gcc`（7.1.0 或更高版本）
- `zlib`

### 编译

```bash
git clone https://github.com/RabbitBio/SWBWA.git
cd SWBWA
make -j4
```

### 构建配置

默认构建使用单 CG 执行、CPE FASTQ 格式化、系统 CPE 分配器、动态 MPI 输入和无序单文件 MPI 输出：

```bash
make print-config
```

FASTQ 格式化始终在 CPE 上执行，没有单独的格式化模式开关。

支持的构建变量如下：

| 变量 | 可选值 | 默认值 |
| --- | --- | --- |
| `EXEC_MODE` | `single`、`cgs`、`cgs_cross` | `single` |
| `CPE_ALLOCATOR` | `system`、`pool` | `system` |
| `HOST_MALLOC_WRAPPER` | `0`、`1` | `1` |
| `HOST_MALLOC_STATS` | `0`、`1` | `0` |
| `HOST_MPE_THREADS` | `1`、`6`（六线程须每进程占用整片六个 CG） | `single` 和 `cgs+system` 为 `1`；`cgs+pool` 和 `cgs_cross` 为 `6` |
| `CPE_KERNEL_OPT` | `0`、`1` | `1` |
| `CPE_LDM_MODE` | `0` 全关、`1` 旧分级池、`2` 手工优化、`3` 统一池 | `cgs_cross + pool` 均为 `3`，其余为 `2`，与 MPI 开关无关 |
| `OUTPUT_SINK` | `file`、`hash` | `file` |
| `CPE_DISCARD_DIGEST` | `0`、`1` | `0` |
| `USE_MPI` | `0`、`1` | `1` |
| `GZIP_INPUT` | `0`、`1` | `1` |
| `GZIP_OUTPUT` | `0`、`1` | `1`；`.gz` 输出名选择 CPE 并行压缩 |
| `MPI_INPUT_MODE` | `static`、`dynamic` | MPI 构建时为 `dynamic` |
| `OUTPUT_MODE` | `split`、`single_unordered`、`single_ordered`、`discard` | MPI dynamic 为 `single_ordered`，MPI static 为 `single_unordered`，非 MPI 为 `split` |
| `MPI_EXACT_READ_INDEX` | `0`、`1` | `1`（精确全局 read 序号） |
| `MPI_TAIL_PERCENT` | `auto`、`0..100` | `auto` |
| `KSW_U8_MODE` | `int32_16`、`float16_16`、`float16_32` | `int32_16` |
| `KSW_I16_MODE` | `scalar_8`、`int32_8` | `int32_8` |
| `MATESW_DUAL_FORWARD` | `0`、`1` | `1` |
| `CPE_PROFILE` | `0`、`1` | `0` |
| `CPE_PROFILE_CG` | `0..5` | `single` 为 `0`，其他为 `5` |
| `OUTPUT_RMA_ONLY` | `0`、`1`（仅限 MPI 单文件输出 profiling） | `0` |
| `DISCARD_HASH_BYTES` | 非负字节数；`0` 检查完整 SAM blob | `0` |

单独编译 `HOST_MALLOC_STATS=1` 可打开堆内存统计。`[SWBWA heap]` 中的
新日志以 `metric=live_requests` 标识。`host_peak` 是主核尚未释放的申请字节峰值，
不含从核池预留。系统堆和池均按从核实际请求字节统计，包括退回系统堆的大对象。
池容量 `pool_backing` 和已划出空间 `pool_used` 仅作诊断，不计入活跃量。
单进程的峰值下界为 `max(host_peak, joint_observed)`，其中后者在阶段边界采样；
上界为 `host_peak + cpe_upper`，其中后者为各从核独立峰值之和。
这不是 RSS，不含栈、LDM、未包装的库和分配器自身开销。统计会在池内增加
逐槽记账空间并改变分配开销，请勿用该版本测性能。
运行时设 `SWBWA_HEAP_TRACE=1`，主核存活量相对上一事件变化至少 64 KiB 时
记录节点本地单调时钟。多个同节点进程按时间合并，不直接加各进程峰值。
MPI 同时指定未用过的 `SWBWA_RANK_REPORT_PREFIX`，各进程独立写
`.heapNNNNNN.log`，避免多进程日志交错。使用前确认 `errors`、`unmatched`、`dropped` 均为零。

`CPE_ALLOCATOR=pool` 在主存中为每个从核预留的空间由 `mem -I` 决定：
指定时 12 MiB，未指定时 24 MiB（384 个从核分别共 4.5、9 GiB）。
未指定 `-I` 的双端比对需跨两次从核调用保留候选。此容量与片上 LDM 预算无关。
用 `-v 4` 查看各批次的 `[CPE pool]` 最高用量。编译参数
`EXTRA_CPPFLAGS=-DSWBWA_CPE_POOL_BYTES_PER_CPE=...` 可同时覆盖两种默认值（单位为字节）。

`float16_32` 属于实验实现，不保证与默认整数 kernel 的 SAM 等价。
`CPE_PROFILE=1` 需要已安装的 LWPF3（`LWPF3_DIR`）；默认关闭从核 profiling，
详细运行诊断需显式使用 `-v 4`。

`MPI_INPUT_MODE` 和 `MPI_EXACT_READ_INDEX` 仅在 `USE_MPI=1` 时生效。
Sunway 的 MPI 启动会在 `MPI_Init_thread` 前设置本进程环境变量
`SWCH_HANG_WHEN_ERROR=0`，覆盖继承的调试挂起设置，使致命错误的 `MPI_Abort`
真正结束作业，而不是停在 `MPID_Abort` 等待调试。不会修改系统 MPI 配置；
元数据、CRC 等正确性检查仍然保留，失败不会作为正常完成处理。
非 MPI 也支持 `OUTPUT_MODE=discard`；非 MPI 的 `split` 保持普通单文件输出，
`single_unordered` 则必须启用 MPI。

默认构建使用 MPI dynamic 输入和有序单文件输出，同时启用 gzip 输入、输出引擎。
输入按 gzip 文件头识别，不依赖文件名；输出路径以 `.gz` 结尾时压缩，否则写普通
SAM。plain/gzip 输入输出的四种组合使用同一个可执行文件，无需重新编译。
默认保留真实磁盘写出。
显式选择 `MPI_INPUT_MODE=static` 时，默认输出保留 `single_unordered`，以兼容普通
FASTQ；static gzip 输入仍可显式指定 `OUTPUT_MODE=single_ordered`。

### Gzip 输入

程序通过文件 magic 自动识别普通 gzip FASTQ；构建示例：

```bash
bash build.sh 6 EXEC_MODE=cgs_cross CPE_ALLOCATOR=pool USE_MPI=0 GZIP_INPUT=1
# 使用与普通 FASTQ 相同的整片资源配置，将可执行程序提交到计算节点。
./SWBWA mem -t 1 -1 -I 170,80,500,1 -o output.sam reference.fa reads_1.fastq.gz reads_2.fastq.gz
```

默认 `SWBWA_GZIP_READER=rapid` 使用从核并行解压，不预建索引，也不先由主核
完整解压一次。可设置 `SWBWA_GZIP_READER=zlib` 对照主核串行解压。
除下文的非 MPI 双端自动估计外，`-K` 表示每 CG 的解压后 FASTQ 批次大小，与压缩流中的探测间隔无关。
解压和比对共享从核运行时，不能同时使用同一批从核；排队等待时间单独统计。
后续比对、SAM 生成和输出流程复用原实现。

从核并行解压使用当前配置的从核运行时，支持 `single` 的标准启动入口和
`cgs` / `cgs_cross` 的整片入口。
输入须为四行、LF 换行且末行有换行符的 FASTQ。非 MPI 路径的 PE 解压后布局需要在从核
分区边界上相容，不相容时明确报错；暂不支持一端普通文件一端 gzip 或 `-p`
交错配对 gzip。参见 [引擎说明](src/gzip/README.md) 和
[回归测试](tests/test_gzip_input.py)。

实验性 MPI gzip 输入让每个 rank 使用本地从核解压：

```bash
bash build.sh 6 EXEC_MODE=cgs_cross CPE_ALLOCATOR=pool USE_MPI=1 \
    MPI_INPUT_MODE=dynamic OUTPUT_MODE=split GZIP_INPUT=1 CPE_LDM_MODE=2
```

`cgs` / `cgs_cross` 每节点配置一个使用整片从核的 rank。
若要每节点六个 rank，使用 `EXEC_MODE=single CPE_ALLOCATOR=system`，每个 rank
只申请一个核组。MPI gzip 要求 `rapid` 后端，支持 `split`、
`single_unordered`、`single_ordered` 和 `discard`。各 rank 协作解码压缩流，
按记录序号交换完整 FASTQ 并组批，不将整个正文汇聚到 rank 0，也不预扫描建索引。
MPI Reader 复用解压核生成的 4 KiB 页换行计数，只检查记录和分区边界，不再在
主核完整解析每条记录。R1 按字节量分区，R2 优先使用相同字节位置，不匹配时
通过换行索引定位相同记录序号；两端使用独立的 CPE 边界，允许长度/字节布局不同。
全部记录格式及 PE 名字仍由 CPE 在格式化时检查。本 rank 的正文不经过 MPI
自发送；必要的大块复制使用既有 MPE 辅助线程。Reader 日志单列本地处理、通信、
READY/EOF 等待及解压等待，不能将这些包含关系重复求和。
精确 read 序号在线累计，不受 `MPI_EXACT_READ_INDEX` 开关影响；根据第一批解码数据
和 `-K` 估计常规块的记录数，direct/local 路径能在 EOF 细分尚未发布的尾块。
`MPI_INPUT_MODE=static` 仍按 rank 轮转分配；`dynamic` 先准备有界的已解压 chunk
窗口，再通过全局单调 RMA 票号动态领取比对任务。需领取票号的数据打包进普通 MPI 窗口，
本地领取复制、远程领取通过 RMA 获取正文和分区元数据，不再固定由解压该块的 rank 比对。
`SWBWA_GZIP_READY_CHUNKS=1..16` 控制每 rank 的就绪块数，默认 4。
窗口内领取无需逐块集体同步；窗口补充需要集体同步。默认允许解压与此前流水线工作
重叠，只有显式设置 `SWBWA_GZIP_DECODE_DRAIN=1` 才在推进解压前等待本地未完成输出。
每 rank 的首块直接移交原缓冲区，
其余块动态领取，RMA 数据窗口按容量复用。单 rank 直接返回数据，不走调度 RMA。
增大窗口会增加内存占用，可能改善窗口尾部的不均衡。这不是任意压缩 offset 的独立
随机访问，窗口边界仍可能等待慢任务。

多 rank dynamic 输入可设置 `SWBWA_GZIP_DYNAMIC_TRANSFER=local`，将 FASTQ 片段保留在
解压来源 rank，由实际执行者直接获取，省去中间 chunk owner 的正文重分布。首批每 rank
最多一个任务，优先匹配本地数据，其余任务仍按递增 RMA 票号领取。`direct` 不做本地性
匹配，`staged` 保留旧路径且仍是默认值。已测试的组合为：

```bash
export SWBWA_GZIP_DYNAMIC_TRANSFER=local
export SWBWA_GZIP_EARLY_FIRST=1
export SWBWA_GZIP_PARALLEL_HISTORY=2
```

提前交付首批任务后再准备动态后缀；历史传播 2 为树形，0（默认）与 1 分别保留串行和
线性并行对照。直接获取模式要求 `SWBWA_GZIP_PREPARE_AHEAD=0`（默认）。新路径仍有
集体补窗和本地复制，不改变解压算法，不等于 gzip 独立随机访问，也不保证所有规模均
加速。详见[直接来源调度](src/gzip/README.md#direct-source-scheduling)。

gzip 的有序输出使用在线 RMA 前缀，在 EOF 后验证总 chunk 数，
也支持 `MPI_INPUT_MODE=static` 构建。`OUTPUT_RMA_ONLY=1` 仅关闭最终写盘；
`SWBWA_OUTPUT_SAMPLE_READS=0` 可将默认每块前 100 条 read 抽样改为完整拼接 SAM
指纹及分块 CRC32 校验。CRC 可按输出顺序合并，但不是分布式 MD5；完整校验耗时
包含在 Stage3 中。详见 [MPI 协议与限制](src/gzip/README.md#mpi-input)。

`CPE_LDM_MODE` 只控制显式私有对象放置，不改变运行时 cache、栈、SIMD 或算法。
模式0关闭新池和历史手工 LDM 申请；模式1关闭旧手工放置，使用每 CPE 32 KiB
分级池接管 malloc/calloc/realloc/free，不适合或放不下的请求回退原交叉段 pool；
模式2关闭新池，保留已验证的手工工作区/阶段复用优化。模式1的 SAM 和公共缓存
query 仍走 heap，不是无条件将所有 malloc 放入 LDM。模式1/2保留40 KiB预算。
模式3是新统一池（B）：保留旧 scratch 复用，并接纳已审计的小对象和紧凑分配器索引；
56 KiB payload及元数据合计受72 KiB预算约束，cache仍由运行参数决定。
B的参数已经内置，正常运行不需要额外环境变量。C的离线参数选择工具保留在
`tools/ldm_policy.py`，不会在程序启动时训练或替换B默认值。
旧的 `CPE_LDM_ALLOC`、`CPE_MANUAL_LDM`、`CPE_LDM_BYTES`、`LDM_SCRATCH_BUDGET`
不再是 Makefile 参数，使用时会明确报错。详细约束见 [LDM 说明](docs/LDM_ALLOCATOR.md)。

```bash
# 可显式选择 0/1/2/3；下面默认B，cgs_cross 必须完整两遍编译。
bash build.sh 8 EXEC_MODE=cgs_cross CPE_ALLOCATOR=pool USE_MPI=0
```

大数据有序正确性验证可编译非MPI `OUTPUT_MODE=split`，运行时设置
`SWBWA_OUTPUT_MD5=1`。程序完整生成并搬运SAM，在输出接口计算去开头header后的
逐字节MD5，不排序、不创建SAM文件，结束时报告MD5、字节数和记录数。
不能与MPI、discard或OUTPUT_RMA_ONLY组合；详见[流式校验](docs/SAM_STREAM_MD5.md)。

双端不指定 `-I` 时，两个程序应指定相同的 `-K`（如 `-K 10000000`）。
这里按两个 mate 的序列碱基总数分批，达到阈值的最后一对仍属于本批；
未指定时阈值为 1000 万乘以 `-t`。每批只估计一次插入片段分布。
这适用于 plain 和非 MPI gzip；MPI gzip 仍根据解压后的字节目标估计每批记录数，
不保证自动估计的 PE 批次与 x86 相同。plain PE 仍要求两个文件的记录字节布局一致。
若超过从核格式化缓冲区或 read 数量上限，请减小 `-K`。

非 MPI、未指定 `-I` 的 plain PE 在阈值达到 1,048,576 个碱基时，将读入块与
比对批次分开。Reader 按字节读入并对齐记录；CPE 格式化时同步统计两端碱基数。
处理线程用各分段的小计找到切点，只在切点所在分段查看逐对长度。跨块组批只复制
描述符，不重新拼接序列和质量字符串。日志中的 `PE physical formatting and batch assembly`
已计入 Stage2，等待读入块的时间单列。较小阈值仍由 Reader 划分比对批次。

单端无需对齐 `-K`。plain MPI 的单端和自动估计的双端会在启动时自动建立全局
read 序号索引。自动估计时需扫描两端 FASTQ，静态分区、动态领票均保持完整批次，
不再拆分尾批。这会增加启动 I/O。指定 `-I` 的双端仍按每 CG 的 FASTQ 字节数解释
`-K`。默认 `MPI_EXACT_READ_INDEX=1` 时，rank 0 在 Pipeline 计时开始前扫描
R1，建立精确的记录前缀索引。这会增加启动 I/O。显式设置 `MPI_EXACT_READ_INDEX=0`
可以跳过这次扫描，改用字节偏移作为同分候选的选择种子。有序输出仍保持输入顺序，
但选中的比对位置可能不同。校验 SAM 时请保留默认值，并确保其他比对参数与基准一致。
MPI gzip 在解压过程中始终在线累计精确 global read ID，不受此开关影响，
不需要额外全文件扫描。

动态 MPI 输入默认使用 `MPI_TAIL_PERCENT=auto`。单 rank 一律不拆尾块。设进程数为 P，原始块数为 N，多 rank 将最后 min(P, ceil(N/10)) 个块的目标大小减半。普通 FASTQ 按 R1 字节划分并对齐记录；gzip 的 `SWBWA_GZIP_DYNAMIC_TRANSFER=local` 或 `direct` 按记录数划分，且只拆最后一个窗口内未发布的块。静态调度、旧的 staged gzip、需要按完整批次推断插入片段分布的 PE 路径均保留原有边界。

普通 FASTQ 的多进程自动调度还会在常规块字节数为偶数、尾部之前有超过 2P 个常规块时，把最前面的 P 个块各分成两半。这样可以更早开始计算，后续字节边界不变。

普通 SAM 的多进程有序输出默认在打包时由辅助线程预约偏移，写入前等待偏移就绪。设置 `SWBWA_PLAIN_PREFIX_AHEAD=0` 恢复同步预约。仅 RMA 模式仍使用同步预约。预约总时长与打包重叠，`writer_wait_s` 是 Writer 实际等待偏移的时间。

所有 `single_ordered` 输出共用两个 64 位 RMA 变量：下一个块 ID 和输出偏移。当前块先完成偏移更新，再交出块 ID。等待者按块 ID 距离自适应轮询，rank 0 批量推进 MPI。设置 `SWBWA_ORDERED_POLL_US=0` 可改成仅让出 CPU、单次推进。两种输入都在结束时校验块总数和输出字节数。

自适应模式下，rank 0 的常规探测批量为 `b=min(2P,128)`，P 是总进程数。读入期间，`SWBWA_ORDERED_EXTRA_PROBES` 限制 Writer 短暂等待时两次定时休眠之间的追加探测次数。默认 `auto` 最多追加 `2P-b` 次；非负整数取其与自动预算的较小值。`0` 关闭读入期间的加速探测。

当 P 大于 b 且加速探测开启时，若 rank 0 的 Writer 连续更新前缀等待提示至少 128 ms，进度线程改为每批探测后让出 CPU，不定时休眠。最后一次提示过期（128 ms）后恢复正常节奏。该阶段批次数单列为 `ordered pressure sustained yields`。Reader 结束后，若 P 大于 b，rank 0 仍需替其他 rank 推进有序输出，因此持续让出 CPU 并探测直至进度线程退出。固定轮询、单进程及非目标 rank 不受此策略影响。

`-v 4` 日志中，`ordered extra probe cap` 和 `peak` 是单个休眠间隔内的上限和实际发放峰值，`budget` 和 `calls` 分别是累计发放的额度和完成的追加探测次数。`ordered drain wall` 是本地 Reader 结束到 Pipeline 返回之间的时长，包含重叠的计算和输出，不是纯等待。`ordered cleanup wall` 是之后到进度线程退出的时长。比较不同进程布局时请使用相同设置，单独标注非默认的消融结果。

运行时 `SWBWA_MPI_TAIL_PERCENT=auto` 选择自动策略，`0` 禁用。正整数 1..100 恢复仅供普通 FASTQ 使用的固定百分比旧策略：尾部块大小为常规块的四分之一，最后两轮再缩小四倍；`SWBWA_MPI_FINE_TAIL_WAVES=0` 可关闭第二次细分。
`OUTPUT_MODE=discard DISCARD_HASH_BYTES=0`（默认）对每次提交的完整 SAM blob 计算指纹；
正整数 `DISCARD_HASH_BYTES=N` 只计算前 N 字节，**仅用于测量哈希成本，不能做全输出正确性验证**。
日志包含 `hash_prefix_bytes`，`scripts/check_discard_hash.py` 会拒绝截短哈希。
`EXTRA_CPPFLAGS` 可传递受 `#ifndef` 保护的实验参数；修改参数后必须完整重编译，
cross 构建仍需 `build.sh` 的两遍流程。

手工模式对已包装的 LDM scratch 使用 40 KiB 总预算，统一池模式使用72 KiB，分配失败回退 heap，
KSW profile 和 mate-dedup 的单次 LDM 上限各为 16 KiB。这不包含完整栈/静态数据用量。
关闭 `CPE_KERNEL_OPT` 时，context + SMEM 会使独立的 24 KiB chain arena 通常回退 heap。
开启后，chain arena 复用收集阶段结束后不再使用的 16 KiB SMEM scratch；
实际容量按 backing allocation 计算，不把 16 KiB 当成 24 KiB 使用。
`-v 4` 的 pool 诊断输出每批次 LDM 峰值、拒绝次数和结束时未归还字节数。

`OUTPUT_MODE=discard` 是 profiling 模式，不生成 SAM 文件。默认会对提交到输出接口的非空 SAM 数据计算与顺序无关的 sum/XOR 指纹；只有在测量哈希开销时才建议设置 `SWBWA_DISCARD_HASH=0`。

只排除最终写盘时，保持原有输出模式，构建时指定 `OUTPUT_SINK=hash`，运行时仍指定
`-o out.sam` 或 `-o out.sam.gz`。程序保留 SAM 打包、gzip 压缩和 MPI 偏移分配，
不打开目标文件。Writer 对最终字节流按本 rank 的提交顺序计算 CRC32。
`-v 4` 下，MPI 单文件还输出各区间的 CRC，按文件偏移而非 rank 顺序合并才能得到整文件 CRC。
常规 chunk 路径额外对未压缩 SAM 计算逐 read 指纹，便于跨格式对照。两项哈希时间均计入
Pipeline，不能当成真实写盘性能。此模式与 discard、RMA-only、流式 MD5、CPE 摘要互斥。
输入队列默认 8 个 chunk，可用 `SWBWA_INPUT_QUEUE_CHUNKS=1..8` 覆盖。

可选的 `CPE_DISCARD_DIGEST=1` 面向整体 discard 吞吐：
哈希移至 stage2 part5 的 CPE 复制 worker，最终 SAM 复制由逐 read 摘要元数据替代。
报告时分别列出 part3、part5 和 stage3，不将输出工作迁移当作比对算法加速。

启用路径要求 `EXEC_MODE=cgs_cross CPE_ALLOCATOR=pool USE_MPI=0`
以及 `OUTPUT_MODE=discard DISCARD_HASH_BYTES=0`。它检查**生成的完整 SAM blob 字节**，仅排除末尾 NUL，
保留逐 read/mate 的 blob 边界及 `calls/bytes/sum/xor` 语义；
**不执行也不验证被跳过的最终 SAM 复制**，日志明确标记
`hash_scope=generated_sam final_sam_copy=0`。正常 SAM 输出模式不变。
`SWBWA_DISCARD_HASH=0` 同时关闭 CPE 哈希，保留 calls/bytes，但不构成 FULL 正确性证据。
构建时传 Make 变量 `CPE_DISCARD_DIGEST`，不要在 `EXTRA_CPPFLAGS` 中重复定义；
修改开关后仍须完整执行两遍构建。

### 按 Chunk 输出与六主核辅助

MPI `single_unordered` 的比对输出以输入 chunk 为单位：一个非空 chunk 只申请
一次 RMA 文件区间，块内保持 read/SAM 顺序，不再将不同 chunk 合并到同一个
64 MiB 区间。该模式全局依然无序；需要输入顺序时使用下文的 `single_ordered`。
打包缓冲按最大块的 SAM 大小增长，64 MiB 只是初始容量。

默认 `GZIP_OUTPUT=1`，指定 `-o output.sam.gz` 即可启用普通 gzip SAM 输出，兼容
`split`、`single_unordered` 和 `single_ordered`。非 MPI 的 `split` 仍输出一个有序文件；
MPI split 文件名为 `output.rank000000.sam.gz`。输入是否压缩与输出无关。

压缩引擎让 64/384 CPE 直接读取已有 SAM 片段，不先在 MPE 拼成大缓冲；六 MPE
构建复用绑核辅助线程生成描述信息。每个压缩任务生成独立的标准 gzip member，
通过 `writev/pwritev` 写出，避免再次拼接压缩数据。有序单文件按输入 chunk ID 和
**压缩后的长度**确定偏移，不把数据汇集到 rank 0。

默认压缩级别为 1，可用 `SWBWA_GZIP_LEVEL=1..9` 调整。
`SWBWA_GZIP_BLOCK_KIB=0` 自动按 CPE 数选择任务大小，`1..4096` 固定大小。
六 MPE 构建可用 `SWBWA_GZIP_PARALLEL_WRITE=1` 让辅助线程并行执行互不重叠的
`pwritev`。这一项默认关闭：带宽受限的共享文件系统并不一定受益；
描述符准备仍默认使用所有配置的 MPE 辅助线程。
默认由 Processor 在比对完成后、进入 writer 队列前压缩该批次，
Writer 持有压缩结果直到写完，让写盘与后续工作重叠。
可用 `SWBWA_GZIP_PREPARE_OUTPUT=0` 恢复由 Writer 请求压缩的路径进行对照。
压缩结果使用五个独立复用槽，
内存开销随最大批次增长。准备时间单独计入 Stage2 与 Stage3 之间的项目，
不能把这部分计时位置变化当作比对加速。
`.gz` 不能与 `OUTPUT_MODE=discard` 或 `SWBWA_OUTPUT_MD5=1` 混用；
`OUTPUT_RMA_ONLY=1` 仍执行压缩并申请压缩后的文件区间，但不实际写盘。
`-v 4` 和 `[SWBWA gzip output ...]` 分别记录主核准备、CPE 执行、运行时等待及 I/O。
详见 [引擎说明](src/gzip/README.md#parallel-sam-compression)。

`single` 和原生大共享（`cgs+system`）默认 `HOST_MPE_THREADS=1`。
`cgs+pool` 和 `cgs_cross` 默认使用六个 MPE，由另外五个 MPE 协助完成 SAM
长度统计、地址分配及输出打包。大共享模式可显式指定 `HOST_MPE_THREADS=1` 或 `6`，
不受 MPI 开关影响。六线程配置要求
每个进程独占整片六个 CG，不能在每节点六 rank 的单 CG 模式使用。
辅助线程不调用 MPI/athread。详见 [chunk 接口与测试](tests/CHUNK_OUTPUT.md)。

六 MPE 构建默认使用六路 positioned `pread`，单 MPE 构建默认保留串行 `fread`。
运行时可用 `SWBWA_INPUT_READERS=0` 单独关闭并行读取；`1..6` 选择 `pread`
及读线程数，但不能超过构建时的 `HOST_MPE_THREADS`。
它仅在同一 chunk 内分摊原始字节读取，不改变 chunk 划分或 read 顺序。
`-v 4` 增加读线程 CPU/缺页统计；已测试单节点 has1/no1 和多节点 no1，
收益取决于文件系统与计算重叠程度，可保留显式关闭用于消融或特定存储环境。见
[输入测试说明](tests/README.md#chunk-output-and-mpe-helpers)。

动态 MPI 输入的 `SWBWA_MPI_TICKET_MODE=distributed|global` 是实验性运行选项，
默认 `distributed` 保持原来的分布式队列。`global` 用 rank 0 的统一 ticket，
减少结束时的空队列扫描，也可能增加 rank 0 竞争。它不改变 chunk 边界、ID 或
精确 read 索引；所有 rank 必须设置一致。A/B 性能比较应同时启用同一种策略，
不能将不同策略的差异全部归因于大共享模式。回归测试见
`tests/test_fastq_scheduler.py`。

```bash
./build.sh 8 EXEC_MODE=cgs_cross CPE_ALLOCATOR=pool USE_MPI=1 \
    MPI_INPUT_MODE=dynamic OUTPUT_MODE=single_unordered HOST_MPE_THREADS=6
```

### 单进程 CPE 核心优化

`CPE_KERNEL_OPT=1` 默认在所有模式启用下列等价实现：

- SMEM/chain 复用同一段 LDM scratch，不改变 seed 的生命周期和算法顺序。
- `ksw_extend2()` 的 EH 和 QP 合计不超过 4096 字节时优先放入 LDM；
  预算不足或请求过大时保留原来的可复用 heap scratch。
- 五字符 alphabet 的 QP 构建共享 query load，保持原来的行布局。
- 整数 SIMD 合并 gap 下限截断，利用 predicate/XOR 实现选择。
- 主核复用 SAM 指针/长度 scratch，消除主核重复写入终止符。

不改变 lane 数量、打分、lazy-F 终止、tie 比较、任务划分；该kernel开关本身不提高LDM预算，预算由LDM模式决定。
用 `CPE_KERNEL_OPT=0` 构建核心对照组；输出 hash 加速和按批次计时独立于此开关。

纯核心示例：单进程六 CG 的 stage2 测量与 FULL 最终复制校验，显式设置 `CPE_DISCARD_DIGEST=0`：

```bash
./build.sh 6 EXEC_MODE=cgs_cross CPE_ALLOCATOR=pool USE_MPI=0 \
    CPE_KERNEL_OPT=1 OUTPUT_MODE=discard DISCARD_HASH_BYTES=0 CPE_DISCARD_DIGEST=0 CPE_PROFILE=0
SWBWA_DISCARD_HASH=1 bsub -I -b -q q_share -n 1 -cgsp 64 -mpecg 6 \
    -share_size 2000 -xmalloc -cross_size 42000 -cache_size 128 -priv_size 16 \
    ./SWBWA mem -v 4 -t 1 -1 -I 170,80,500,1 -o ignored.sam \
    ref.fa read1.fq read2.fq
```

`-1` 将三个 stage 串行执行。比较 stage2 和其内部 part3，不把输入波动或 hash 加速
算作 CPE 比对加速。正确性检查必须同时匹配 `calls/bytes/sum/xor`，
并确认 `enabled=1 hash_prefix_bytes=0`。指纹是回归检查，不是无碰撞证明或 SAM MD5。

测试 CPE 摘要时，用下列命令重新构建，再使用上面的运行命令。FULL 校验覆盖生成的 SAM
（`hash_scope=generated_sam`），不验证被跳过的最终复制。

```bash
./build.sh 6 EXEC_MODE=cgs_cross CPE_ALLOCATOR=pool USE_MPI=0 \
    OUTPUT_MODE=discard DISCARD_HASH_BYTES=0 CPE_DISCARD_DIGEST=1 CPE_PROFILE=0
```

本机可运行 `bash tests/run_host_checks.sh` 和 `bash tests/run_cpe_kernel_checks.sh`。
后者使用编译器向量适配层和 sanitizer 比较实际 CPE 函数，不替代神威端完整输出验证。

示例：

```bash
make clean
make -j4 EXEC_MODE=cgs CPE_ALLOCATOR=system
```

切换构建模式前请先执行 `make clean`，因为 Make 不会根据所有编译宏的变化自动重新编译旧对象。

交叉段执行需要重新生成 CPE 布局和重定位数据：

```bash
./build.sh 8 EXEC_MODE=cgs_cross CPE_ALLOCATOR=system
```

`build.sh` 的第一个参数是并行编译数，后面直接传入 Make 变量。它会自动完成占位布局构建、ELF 段地址提取、布局头文件生成、第二遍构建以及交叉段重定位信息生成。

常用配置示例：

```bash
./build.sh 8 EXEC_MODE=single CPE_ALLOCATOR=system USE_MPI=0
./build.sh 8 EXEC_MODE=cgs CPE_ALLOCATOR=pool USE_MPI=0
./build.sh 8 EXEC_MODE=cgs_cross CPE_ALLOCATOR=pool USE_MPI=0
./build.sh 8 EXEC_MODE=cgs_cross CPE_ALLOCATOR=pool USE_MPI=1 \
    MPI_INPUT_MODE=dynamic OUTPUT_MODE=single_unordered
```

## 基本用法

### 建立参考序列索引

SWBWA 兼容由 [bwamem](https://github.com/lh3/bwa) 生成的索引文件。

```bash
./SWBWA index ref.fa
```

### 比对 reads

单端测序：

```bash
./SWBWA mem ref.fa reads.fq -o aln.sam
```

双端测序：

```bash
./SWBWA mem ref.fa read1.fq read2.fq -o aln.sam
```

MPI 作业中每个 rank 独立读取自己的 FASTQ 区间，不由 rank 0 把整个输入读入内存：

```bash
bsub -I -b -q q_share -N 1 -np 6 -cgsp 64 \
  -share_size 12000 -cache_size 128 -priv_size 16 \
  ./SWBWA mem -t 1 -1 -K 5000000 -o out.sam \
  ref.fa read1.fq read2.fq
```

`OUTPUT_MODE=split` 为每个 rank 生成独立输出；`single_unordered` 使用 MPI RMA 原子申请单文件区间，但不保证记录顺序；`discard` 不写 SAM，适合测量 stage2 性能。

对于未压缩 FASTQ，默认 MPI dynamic 输出模式 `OUTPUT_MODE=single_ordered` 需要 dynamic 输入，自动选择全局单调
input ticket；若显式设置 `SWBWA_MPI_TICKET_MODE=distributed` 则报错，避免有界
队列等待前缀时发生环形依赖。它通过 RMA 传递64位 chunk offset，每个 rank 保留
自己的 SAM 并直接 pwrite，不需要排序、不搬运 SAM 到 master，也不逐chunk做全局
barrier。暂不写header。`OUTPUT_RMA_ONLY=1` 可以仅关闭磁盘写出，保留有序依赖。
有序与无序是不同工作负载，不能将二者混作加速比。详见
[实现与验证限制](tests/ORDERED_OUTPUT.md)。

统一运行入口只负责提交作业，不负责重新编译：

```bash
./run.sh single -- ./SWBWA mem -t 1 -o out.sam ref.fa reads.fq
./run.sh cgs_cross -- ./SWBWA mem -t 1 -o out.sam ref.fa reads.fq
./run.sh mpi --nodes 1 --ranks 6 -- \
  ./SWBWA mem -t 1 -K 5000000 -o out.sam ref.fa reads.fq
```

测试脚本和结果目录约定见 [`scripts/README.md`](scripts/README.md) 与 [`correctness_results/README.md`](correctness_results/README.md)。

远程登录地址、账号、凭据和私人运维说明请在仓库之外保存，不要提交到 Git。实验脚本所需的远程连接参数应通过本地环境变量显式传入。

## 获取帮助

```bash
./SWBWA mem
```

该命令会显示完整的参数说明。
