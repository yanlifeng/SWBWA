# Toolchain
CC  = mpicc
CXX = mpicxx
AR  = ar

# SWBWA configuration
#
# EXEC_MODE:    single | cgs | cgs_cross
# CPE_ALLOCATOR: system | pool
# HOST_MALLOC_WRAPPER: 0 | 1
# HOST_MALLOC_STATS:   0 | 1 (requires HOST_MALLOC_WRAPPER=1)
# HOST_MPE_THREADS:    1 | 6 (six requires a full-chip cgs/cgs_cross allocation)
# CPE_PROFILE:         0 | 1
# CPE_PROFILE_CG:      CG sampled by LWPF when CPE_PROFILE=1 (0..5)
# KSW_U8_MODE:         int32_16 | float16_16 | float16_32 (default: int32_16)
# KSW_I16_MODE:        scalar_8 | int32_8 (default: int32_8)
# MATESW_DUAL_FORWARD: 0 | 1 (150 bp same-PE forward KSW 16+16 path)
# USE_MPI:       0 | 1
# CPE_KERNEL_OPT: 0 | 1 (default: 1)
# CPE_LDM_MODE:   0 (off) | 1 (legacy tiered pool) | 2 (manual) | 3 (unified pool)
# Unified pool defaults on for cgs_cross+pool; other builds use manual.
# OUTPUT_MODE:   split | single_unordered | single_ordered | discard
# OUTPUT_SINK:   file (default) | hash (preserve output layout, omit file writes)
# GZIP_OUTPUT:   0 | 1 (.gz output; independent of GZIP_INPUT)
# HADA_IO:       0 | 1 (enable the optional HADA client; requires USE_MPI=0)
# OUTPUT_RMA_ONLY: 0 | 1 (dynamic single-file benchmark, no disk writes)
# DISCARD_HASH_BYTES: 0 hashes each full SAM blob; N is profiling only
# CPE_DISCARD_DIGEST: 0 | 1 (opt-in shortcut for full discard, non-MPI cross+pool)
# MPI-only options:
#   MPI_INPUT_MODE: static | dynamic
#   MPI_EXACT_READ_INDEX: 0 | 1 (default 1: pre-scan plain FASTQ for exact n_processed;
#                               gzip always counts exact read IDs online)
#   MPI_TAIL_PERCENT: auto (rank wave), 0 (off), 1..100 (legacy plain)
EXEC_MODE           ?= single
CPE_ALLOCATOR       ?= system
HOST_MALLOC_WRAPPER ?= 1
HOST_MALLOC_STATS   ?= 0
HOST_MPE_THREADS    ?= $(if $(filter cgs_cross:% cgs:pool,$(EXEC_MODE):$(CPE_ALLOCATOR)),6,1)
CPE_PROFILE         ?= 0
CPE_PROFILE_CG      ?= $(if $(filter single,$(EXEC_MODE)),0,5)
KSW_U8_MODE         ?= int32_16
KSW_I16_MODE        ?= int32_8
MATESW_DUAL_FORWARD ?= 1
GZIP_INPUT          ?= 1
GZIP_OUTPUT         ?= 1
HADA_IO             ?= 0
LWPF3_DIR            ?= ../lwpf3

USE_MPI              ?= 1
CPE_KERNEL_OPT       ?= 1
CPE_LDM_MODE         ?= $(if $(filter cgs_cross:pool,$(EXEC_MODE):$(CPE_ALLOCATOR)),3,2)
ifeq ($(USE_MPI),1)
MPI_INPUT_MODE       ?= dynamic
# Plain FASTQ ordered output requires dynamic scheduling; preserve static usage.
OUTPUT_MODE          ?= $(if $(filter static,$(MPI_INPUT_MODE)),single_unordered,single_ordered)
MPI_EXACT_READ_INDEX ?= 1
MPI_TAIL_PERCENT     ?= auto
else
OUTPUT_MODE          ?= split
endif
DISCARD_HASH_BYTES   ?= 0
OUTPUT_SINK          ?= file
OUTPUT_RMA_ONLY      ?= 0
CPE_DISCARD_DIGEST   ?= 0

ifeq ($(USE_MPI),1)
MPI_LINK_VARIANT := multi_static
else
MPI_LINK_VARIANT := wrapper_default
endif

VALID_EXEC_MODES     := single cgs cgs_cross
VALID_CPE_ALLOCATORS := system pool
VALID_BOOLEAN_VALUES := 0 1
ifneq ($(words $(HADA_IO)),1)
$(error HADA_IO must be 0 or 1)
endif
ifeq ($(filter $(VALID_BOOLEAN_VALUES),$(HADA_IO)),)
$(error HADA_IO must be 0 or 1)
endif
ifeq ($(HADA_IO):$(USE_MPI),1:1)
$(error HADA_IO=1 currently supports non-MPI plain files only)
endif
ifneq ($(words $(GZIP_INPUT)),1)
$(error GZIP_INPUT must be 0 or 1)
endif
ifeq ($(filter $(VALID_BOOLEAN_VALUES),$(GZIP_INPUT)),)
$(error GZIP_INPUT must be 0 or 1)
endif
ifneq ($(words $(GZIP_OUTPUT)),1)
$(error GZIP_OUTPUT must be 0 or 1)
endif
ifeq ($(filter $(VALID_BOOLEAN_VALUES),$(GZIP_OUTPUT)),)
$(error GZIP_OUTPUT must be 0 or 1)
endif
VALID_KSW_U8_MODES    := int32_16 float16_16 float16_32
VALID_KSW_I16_MODES   := scalar_8 int32_8
VALID_MPI_INPUT_MODES := static dynamic
VALID_OUTPUT_MODES   := split single_unordered single_ordered discard

ifneq ($(words $(HOST_MPE_THREADS)),1)
$(error HOST_MPE_THREADS must be 1 or 6)
endif
ifeq ($(filter 1 6,$(HOST_MPE_THREADS)),)
$(error HOST_MPE_THREADS must be 1 or 6)
endif
ifeq ($(HOST_MPE_THREADS):$(EXEC_MODE),6:single)
$(error HOST_MPE_THREADS=6 requires EXEC_MODE=cgs or cgs_cross)
endif

ifneq ($(words $(OUTPUT_SINK)),1)
$(error OUTPUT_SINK must be file or hash)
endif
ifeq ($(filter file hash,$(OUTPUT_SINK)),)
$(error OUTPUT_SINK must be file or hash)
endif
ifeq ($(OUTPUT_SINK),hash)
ifneq ($(filter discard,$(OUTPUT_MODE))$(filter 1,$(OUTPUT_RMA_ONLY) $(CPE_DISCARD_DIGEST)),)
$(error OUTPUT_SINK=hash cannot be combined with discard, OUTPUT_RMA_ONLY or CPE_DISCARD_DIGEST)
endif
endif
ifneq ($(words $(OUTPUT_RMA_ONLY)),1)
$(error OUTPUT_RMA_ONLY must be 0 or 1)
endif
ifeq ($(filter $(VALID_BOOLEAN_VALUES),$(OUTPUT_RMA_ONLY)),)
$(error OUTPUT_RMA_ONLY must be 0 or 1)
endif
ifeq ($(OUTPUT_RMA_ONLY),1)
ifneq ($(USE_MPI),1)
$(error OUTPUT_RMA_ONLY=1 requires MPI input)
endif
ifeq ($(filter $(OUTPUT_MODE),single_unordered single_ordered),)
$(error OUTPUT_RMA_ONLY=1 requires single-file output)
endif
endif

# Fail on retired options instead of silently building an unintended ablation.
$(foreach option,CPE_LDM_ALLOC CPE_MANUAL_LDM CPE_LDM_BYTES LDM_SCRATCH_BUDGET,\
  $(if $(filter undefined,$(origin $(option))),,$(error $(option) is retired; use CPE_LDM_MODE=0, 1, 2 or 3)))
ifneq ($(words $(CPE_LDM_MODE)),1)
$(error CPE_LDM_MODE must be 0, 1, 2 or 3)
endif
ifeq ($(filter 0 1 2 3,$(CPE_LDM_MODE)),)
$(error CPE_LDM_MODE must be 0, 1, 2 or 3)
endif
ifneq ($(filter 1 3,$(CPE_LDM_MODE)),)
ifneq ($(EXEC_MODE):$(CPE_ALLOCATOR),cgs_cross:pool)
$(error CPE_LDM_MODE=$(CPE_LDM_MODE) requires cgs_cross+pool)
endif
ifeq ($(CPE_LDM_MODE):$(USE_MPI),1:1)
$(error Legacy CPE_LDM_MODE=1 requires non-MPI cgs_cross+pool)
endif
endif

ifeq ($(filter $(EXEC_MODE),$(VALID_EXEC_MODES)),)
$(error EXEC_MODE must be one of: $(VALID_EXEC_MODES))
endif
ifeq ($(filter $(CPE_ALLOCATOR),$(VALID_CPE_ALLOCATORS)),)
$(error CPE_ALLOCATOR must be one of: $(VALID_CPE_ALLOCATORS))
endif
ifeq ($(filter $(HOST_MALLOC_WRAPPER),$(VALID_BOOLEAN_VALUES)),)
$(error HOST_MALLOC_WRAPPER must be 0 or 1)
endif
ifeq ($(filter $(HOST_MALLOC_STATS),$(VALID_BOOLEAN_VALUES)),)
$(error HOST_MALLOC_STATS must be 0 or 1)
endif
ifeq ($(filter $(CPE_PROFILE),$(VALID_BOOLEAN_VALUES)),)
$(error CPE_PROFILE must be 0 or 1)
endif
ifeq ($(filter $(KSW_U8_MODE),$(VALID_KSW_U8_MODES)),)
$(error KSW_U8_MODE must be one of: $(VALID_KSW_U8_MODES))
endif
ifeq ($(filter $(KSW_I16_MODE),$(VALID_KSW_I16_MODES)),)
$(error KSW_I16_MODE must be one of: $(VALID_KSW_I16_MODES))
endif
ifeq ($(filter $(MATESW_DUAL_FORWARD),$(VALID_BOOLEAN_VALUES)),)
$(error MATESW_DUAL_FORWARD must be 0 or 1)
endif
ifeq ($(CPE_PROFILE),1)
ifeq ($(filter $(CPE_PROFILE_CG),0 1 2 3 4 5),)
$(error CPE_PROFILE_CG must be between 0 and 5)
endif
ifeq ($(EXEC_MODE),single)
ifneq ($(CPE_PROFILE_CG),0)
$(error EXEC_MODE=single requires CPE_PROFILE_CG=0)
endif
endif
endif
ifeq ($(HOST_MALLOC_STATS),1)
ifneq ($(HOST_MALLOC_WRAPPER),1)
$(error HOST_MALLOC_STATS=1 requires HOST_MALLOC_WRAPPER=1)
endif
endif
ifeq ($(filter $(USE_MPI),$(VALID_BOOLEAN_VALUES)),)
$(error USE_MPI must be 0 or 1)
endif
ifneq ($(words $(CPE_KERNEL_OPT)),1)
$(error CPE_KERNEL_OPT must be 0 or 1)
endif
ifeq ($(filter $(VALID_BOOLEAN_VALUES),$(CPE_KERNEL_OPT)),)
$(error CPE_KERNEL_OPT must be 0 or 1)
endif
ifneq ($(words $(CPE_DISCARD_DIGEST)),1)
$(error CPE_DISCARD_DIGEST must be 0 or 1)
endif
ifeq ($(filter $(VALID_BOOLEAN_VALUES),$(CPE_DISCARD_DIGEST)),)
$(error CPE_DISCARD_DIGEST must be 0 or 1)
endif
ifeq ($(USE_MPI),1)
ifneq ($(words $(MPI_EXACT_READ_INDEX)),1)
$(error MPI_EXACT_READ_INDEX must be 0 or 1)
endif
ifeq ($(filter $(VALID_BOOLEAN_VALUES),$(MPI_EXACT_READ_INDEX)),)
$(error MPI_EXACT_READ_INDEX must be 0 or 1)
endif
ifeq ($(MPI_TAIL_PERCENT),auto)
MPI_TAIL_SETTING := -1
else
ifeq ($(shell printf '%s\n' "$(MPI_TAIL_PERCENT)" | LC_ALL=C grep -Eq '^(0|[1-9][0-9]*)$$' && test "$(MPI_TAIL_PERCENT)" -le 100 2>/dev/null && echo 1),)
$(error MPI_TAIL_PERCENT must be auto or a decimal integer in 0..100, without leading zeros)
endif
MPI_TAIL_SETTING := $(MPI_TAIL_PERCENT)
endif
ifeq ($(filter $(MPI_INPUT_MODE),$(VALID_MPI_INPUT_MODES)),)
$(error MPI_INPUT_MODE must be one of: $(VALID_MPI_INPUT_MODES))
endif
endif
ifeq ($(shell printf '%s\n' "$(DISCARD_HASH_BYTES)" | LC_ALL=C grep -Eq '^(0|[1-9][0-9]*)$$' && test "$(DISCARD_HASH_BYTES)" -le 2147483647 2>/dev/null && echo 1),)
$(error DISCARD_HASH_BYTES must be a decimal integer in 0..2147483647, without leading zeros)
endif
ifeq ($(filter $(OUTPUT_MODE),$(VALID_OUTPUT_MODES)),)
$(error OUTPUT_MODE must be one of: $(VALID_OUTPUT_MODES))
endif
ifeq ($(USE_MPI):$(OUTPUT_MODE),0:single_unordered)
$(error OUTPUT_MODE=single_unordered requires USE_MPI=1)
endif
ifeq ($(OUTPUT_MODE),single_ordered)
ifneq ($(USE_MPI),1)
$(error OUTPUT_MODE=single_ordered requires USE_MPI=1)
endif
ifneq ($(MPI_INPUT_MODE),dynamic)
ifneq ($(GZIP_INPUT),1)
$(error OUTPUT_MODE=single_ordered requires dynamic FASTQ input or GZIP_INPUT=1)
endif
endif
endif
ifeq ($(CPE_DISCARD_DIGEST):$(OUTPUT_MODE),1:discard)
ifneq ($(EXEC_MODE):$(CPE_ALLOCATOR):$(USE_MPI),cgs_cross:pool:0)
$(error CPE_DISCARD_DIGEST=1 requires non-MPI cgs_cross+pool)
endif
ifneq ($(DISCARD_HASH_BYTES),0)
$(error CPE_DISCARD_DIGEST=1 requires DISCARD_HASH_BYTES=0)
endif
endif

EXEC_MODE_VALUE_single    := SWBWA_EXEC_SINGLE_CG
EXEC_MODE_VALUE_cgs       := SWBWA_EXEC_CGS
EXEC_MODE_VALUE_cgs_cross := SWBWA_EXEC_CGS_CROSS
CPE_ALLOC_VALUE_system    := SWBWA_CPE_ALLOC_SYSTEM
CPE_ALLOC_VALUE_pool      := SWBWA_CPE_ALLOC_POOL
CPE_MALLOC_WRAPPER_system := $(HOST_MALLOC_STATS)
CPE_MALLOC_WRAPPER_pool   := 1
MPI_INPUT_MODE_VALUE_static  := SWBWA_MPI_INPUT_STATIC
MPI_INPUT_MODE_VALUE_dynamic := SWBWA_MPI_INPUT_DYNAMIC
OUTPUT_MODE_VALUE_split            := SWBWA_OUTPUT_SPLIT
OUTPUT_MODE_VALUE_single_unordered := SWBWA_OUTPUT_SINGLE_UNORDERED
OUTPUT_MODE_VALUE_single_ordered   := SWBWA_OUTPUT_SINGLE_ORDERED
OUTPUT_MODE_VALUE_discard          := SWBWA_OUTPUT_DISCARD
KSW_U8_MODE_VALUE_int32_16         := SWBWA_KSW_U8_INT32_16
KSW_U8_MODE_VALUE_float16_16       := SWBWA_KSW_U8_FLOAT16_16
KSW_U8_MODE_VALUE_float16_32       := SWBWA_KSW_U8_FLOAT16_32
KSW_I16_MODE_VALUE_scalar_8        := SWBWA_KSW_I16_SCALAR_8
KSW_I16_MODE_VALUE_int32_8         := SWBWA_KSW_I16_INT32_8

SWBWA_CPPFLAGS := \
	-DSWBWA_EXEC_MODE=$(EXEC_MODE_VALUE_$(EXEC_MODE)) \
	-DSWBWA_CPE_ALLOC_MODE=$(CPE_ALLOC_VALUE_$(CPE_ALLOCATOR)) \
	-DSWBWA_ENABLE_HOST_MALLOC_WRAPPER=$(HOST_MALLOC_WRAPPER) \
	-DSWBWA_ENABLE_HOST_MALLOC_STATS=$(HOST_MALLOC_STATS) \
	-DSWBWA_HOST_MPE_THREADS=$(HOST_MPE_THREADS) \
	-DSWBWA_ENABLE_CPE_MALLOC_WRAPPER=$(CPE_MALLOC_WRAPPER_$(CPE_ALLOCATOR)) \
	-DSWBWA_ENABLE_CPE_PROFILE=$(CPE_PROFILE) \
	-DSWBWA_CPE_PROFILE_CG=$(CPE_PROFILE_CG) \
	-DSWBWA_KSW_U8_MODE=$(KSW_U8_MODE_VALUE_$(KSW_U8_MODE)) \
	-DSWBWA_KSW_I16_MODE=$(KSW_I16_MODE_VALUE_$(KSW_I16_MODE)) \
	-DSWBWA_ENABLE_MATESW_DUAL_FORWARD=$(MATESW_DUAL_FORWARD) \
	-DSWBWA_ENABLE_GZIP_INPUT=$(GZIP_INPUT) \
	-DSWBWA_ENABLE_GZIP_OUTPUT=$(GZIP_OUTPUT) \
	-DSWBWA_ENABLE_HADA=$(HADA_IO) \
	-DSWBWA_USE_MPI=$(USE_MPI) \
	-DSWBWA_ENABLE_CPE_KERNEL_OPT=$(CPE_KERNEL_OPT) \
	-DSWBWA_CPE_LDM_MODE=$(CPE_LDM_MODE) \
	-DSWBWA_CPE_DISCARD_DIGEST=$(CPE_DISCARD_DIGEST) \
	-DSWBWA_DISCARD_HASH_BYTES=$(DISCARD_HASH_BYTES) \
	-DSWBWA_OUTPUT_RMA_ONLY=$(OUTPUT_RMA_ONLY) \
	-DSWBWA_OUTPUT_HASH_SINK=$(if $(filter hash,$(OUTPUT_SINK)),1,0) \
	-DSWBWA_OUTPUT_MODE=$(OUTPUT_MODE_VALUE_$(OUTPUT_MODE))

ifeq ($(USE_MPI),1)
SWBWA_CPPFLAGS += \
	-DSWBWA_MPI_INPUT_MODE=$(MPI_INPUT_MODE_VALUE_$(MPI_INPUT_MODE)) \
	-DSWBWA_MPI_EXACT_READ_INDEX=$(MPI_EXACT_READ_INDEX) \
	-DSWBWA_MPI_DEFAULT_TAIL_PERCENT=$(MPI_TAIL_SETTING)
endif

# Compiler and linker options
OPTFLAGS  ?= -O2
WARNFLAGS ?= -Wall -Wno-unused-function
DBGFLAGS  ?= -g
INCLUDE_DIR := include
CONFIG_HEADER := $(INCLUDE_DIR)/swbwa_config.h
DEPFLAGS := -MMD -MP

# EXTRA_CPPFLAGS is a passthrough for one-off overrides of the #ifndef-guarded
# tunables in swbwa_config.h, e.g. EXTRA_CPPFLAGS=-DSWBWA_CPE_POOL_BYTES_PER_CPE=...
CPPFLAGS += -include $(CONFIG_HEADER) $(SWBWA_CPPFLAGS) $(EXTRA_CPPFLAGS)
DFLAGS   += -DHAVE_PTHREAD
INCLUDES += -I$(INCLUDE_DIR)
ifeq ($(CPE_PROFILE),1)
INCLUDES += -I$(LWPF3_DIR)
endif
CFLAGS   += $(WARNFLAGS) $(DBGFLAGS) $(OPTFLAGS) -D_GNU_SOURCE -D_FILE_OFFSET_BITS=64
CXXFLAGS += -std=c++11
LDFLAGS  +=

HOST_ARCH_FLAGS  := -mhost -fPIC -mieee -mftz -faddress_align=32
SLAVE_ARCH_FLAGS := -mslave -msimd -fPIC -mieee -mftz -faddress_align=64
HYBRID_FLAGS     := -mhybrid

LIBS := -Wl,-q -lm -lz -lpthread -lm_slave
ifeq ($(HADA_IO),1)
LIBS += -lhadafsclient -lswverbs_ft_perf
endif
ifeq ($(shell uname -s),Linux)
LIBS += -lrt
endif

# Targets and objects
PROG := SWBWA

HOST_DIR := src/host

LIB_OBJS := $(addprefix $(HOST_DIR)/, \
	utils.o kthread.o kstring.o ksw.o bwt.o bntseq.o bwa.o bwamem.o \
	bwamem_pair.o bwamem_extra.o malloc_wrap.o QSufSort.o bwt_gen.o \
	rope.o rle.o is.o bwtindex.o)

APP_OBJS := $(addprefix $(HOST_DIR)/, \
	bwashm.o bwase.o bwaseqio.o bwtgap.o bwtaln.o bamlite.o bwape.o \
	kopen.o pemerge.o maxk.o bwtsw2_core.o bwtsw2_main.o bwtsw2_aux.o \
	bwt_lite.o bwtsw2_chain.o fastmap.o bwtsw2_pair.o swbwa_mpi.o \
	swbwa_output.o swbwa_sam_md5.o swbwa_cpe_profile.o swbwa_host_workers.o swbwa_input.o)
ifeq ($(HADA_IO),1)
APP_OBJS += $(HOST_DIR)/swbwa_io.o
endif

SLAVE_DIR     := src/slave
SLAVE_SOURCES := $(wildcard $(SLAVE_DIR)/*.c)
SLAVE_OBJECTS := $(SLAVE_SOURCES:.c=.o)
GZIP_DIR := src/gzip
GZIP_OBJECTS :=
GZIP_HOST_OBJECTS :=
ifneq ($(filter 1,$(GZIP_INPUT) $(GZIP_OUTPUT)),)
GZIP_CPE_OBJECTS := $(addprefix $(GZIP_DIR)/, codec_job.o backend_cpe.o)
GZIP_ZLIB_OBJECTS := $(addprefix $(GZIP_DIR)/z_, $(addsuffix .o,adler32 crc32 deflate trees zutil))
GZIP_FLAGS := -DSWBWA_CODEC_LDM=2
GZIP_CPE_FLAGS = $(GZIP_FLAGS) -DSWBWA_CODEC_CPE=1 -DZ_PREFIX -I$(GZIP_DIR)/vendor/zlib
GZIP_OBJECTS = $(GZIP_HOST_OBJECTS) $(GZIP_CPE_OBJECTS) $(GZIP_ZLIB_OBJECTS) $(GZIP_DIR)/backend_swbwa.o
endif
ifeq ($(GZIP_OUTPUT),1)
GZIP_HOST_OBJECTS += $(GZIP_DIR)/output.o
endif
ifeq ($(GZIP_INPUT),1)
GZIP_HOST_OBJECTS += $(addprefix $(GZIP_DIR)/, input.o gzip_stream.o rapid_reader.o)
GZIP_HOST_OBJECTS += $(addprefix $(GZIP_DIR)/, mpe_decode.o mpe_codec_job.o mpe_rapid_firstpass.o)
ifeq ($(USE_MPI),1)
GZIP_HOST_OBJECTS += $(addprefix $(GZIP_DIR)/, mpi_decoder.o mpi_input.o fastq_frame.o)
endif
GZIP_CPE_OBJECTS += $(GZIP_DIR)/rapid_firstpass.o
GZIP_FLAGS += -DSWBWA_CODEC_RAPID=1
endif
DEPFILES      := $(LIB_OBJS:.o=.d) $(APP_OBJS:.o=.d) \
	$(HOST_DIR)/main.d $(SLAVE_OBJECTS:.o=.d) $(GZIP_OBJECTS:.o=.d)

.PHONY: all clean depend print-config
.SUFFIXES:

all: $(PROG)

print-config:
	@echo "EXEC_MODE=$(EXEC_MODE)"
	@echo "CPE_ALLOCATOR=$(CPE_ALLOCATOR)"
	@echo "HOST_MALLOC_WRAPPER=$(HOST_MALLOC_WRAPPER)"
	@echo "HOST_MALLOC_STATS=$(HOST_MALLOC_STATS)"
	@echo "HOST_MPE_THREADS=$(HOST_MPE_THREADS)"
	@echo "CPE_PROFILE=$(CPE_PROFILE)"
	@echo "KSW_U8_MODE=$(KSW_U8_MODE)"
	@echo "KSW_I16_MODE=$(KSW_I16_MODE)"
	@echo "MATESW_DUAL_FORWARD=$(MATESW_DUAL_FORWARD)"
ifeq ($(CPE_PROFILE),1)
	@echo "CPE_PROFILE_CG=$(CPE_PROFILE_CG)"
	@echo "LWPF3_DIR=$(LWPF3_DIR)"
endif
	@echo "USE_MPI=$(USE_MPI)"
	@echo "CPE_KERNEL_OPT=$(CPE_KERNEL_OPT)"
	@echo "CPE_LDM_MODE=$(CPE_LDM_MODE)"
	@echo "CPE_DISCARD_DIGEST=$(CPE_DISCARD_DIGEST)"
	@echo "GZIP_INPUT=$(GZIP_INPUT)"
	@echo "GZIP_OUTPUT=$(GZIP_OUTPUT)"
	@echo "HADA_IO=$(HADA_IO)"
	@echo "OUTPUT_MODE=$(OUTPUT_MODE)"
	@echo "OUTPUT_SINK=$(OUTPUT_SINK)"
	@echo "OUTPUT_RMA_ONLY=$(OUTPUT_RMA_ONLY)"
	@echo "DISCARD_HASH_BYTES=$(DISCARD_HASH_BYTES)"
ifeq ($(USE_MPI),1)
	@echo "MPI_INPUT_MODE=$(MPI_INPUT_MODE)"
	@echo "MPI_EXACT_READ_INDEX=$(MPI_EXACT_READ_INDEX)"
	@echo "MPI_TAIL_PERCENT=$(MPI_TAIL_PERCENT)"
endif
	@echo "MPI_LINK_VARIANT=$(MPI_LINK_VARIANT)"

# Compile rules
ifeq ($(HADA_IO),1)
$(HOST_DIR)/swbwa_io.o: INCLUDES += -I/usr/sw/include
endif

$(filter-out $(addprefix $(GZIP_DIR)/,output.o mpe_decode.o mpe_codec_job.o mpe_rapid_firstpass.o),$(GZIP_HOST_OBJECTS)): $(GZIP_DIR)/%.o: $(GZIP_DIR)/%.cpp $(CONFIG_HEADER)
	$(CXX) $(HOST_ARCH_FLAGS) -c $(DEPFLAGS) $(CFLAGS) $(CXXFLAGS) $(INCLUDES) $(CPPFLAGS) $(GZIP_FLAGS) $< -o $@

$(GZIP_DIR)/output.o: $(GZIP_DIR)/output.c $(CONFIG_HEADER)
	$(CC) $(HOST_ARCH_FLAGS) -c $(DEPFLAGS) $(CFLAGS) $(INCLUDES) $(CPPFLAGS) $< -o $@

$(GZIP_DIR)/backend_swbwa.o: $(GZIP_DIR)/backend_swbwa.c $(CONFIG_HEADER)
	$(CC) $(HOST_ARCH_FLAGS) -c $(DEPFLAGS) $(CFLAGS) $(INCLUDES) $(CPPFLAGS) $< -o $@

GZIP_MPE_SYMBOLS := -Dswbwa_codec_execute=swbwa_codec_execute_mpe \
	-Dswbwa_codec_gzip_worker=swbwa_codec_gzip_worker_mpe \
	-Dswbwa_rapid_discover=swbwa_rapid_discover_mpe

$(GZIP_DIR)/mpe_decode.o: $(GZIP_DIR)/mpe_decode.c $(CONFIG_HEADER)
	$(CC) $(HOST_ARCH_FLAGS) -c $(DEPFLAGS) $(CFLAGS) $(INCLUDES) $(CPPFLAGS) $< -o $@

$(GZIP_DIR)/mpe_codec_job.o: $(GZIP_DIR)/codec_job.c $(CONFIG_HEADER)
	$(CC) $(HOST_ARCH_FLAGS) -c $(DEPFLAGS) $(CFLAGS) $(INCLUDES) $(CPPFLAGS) $(GZIP_FLAGS) $(GZIP_MPE_SYMBOLS) $< -o $@

$(GZIP_DIR)/mpe_rapid_firstpass.o: $(GZIP_DIR)/rapid_firstpass.cpp $(CONFIG_HEADER)
	$(CXX) $(HOST_ARCH_FLAGS) -c $(DEPFLAGS) $(CFLAGS) $(INCLUDES) $(CPPFLAGS) $(GZIP_FLAGS) -USWBWA_CODEC_LDM -DSWBWA_CODEC_LDM=0 -DSWBWA_CODEC_MPE=1 $(GZIP_MPE_SYMBOLS) -std=c++17 -DNDEBUG -I$(GZIP_DIR)/vendor/rapidgzip $< -o $@

$(GZIP_DIR)/codec_job.o: $(GZIP_DIR)/codec_job.c
	$(CC) $(SLAVE_ARCH_FLAGS) -c $(DEPFLAGS) $(CFLAGS) $(INCLUDES) $(CPPFLAGS) $(GZIP_CPE_FLAGS) $< -o $@

$(GZIP_DIR)/backend_cpe.o: $(GZIP_DIR)/backend_cpe.c
	$(CC) $(SLAVE_ARCH_FLAGS) -c $(DEPFLAGS) $(CFLAGS) $(INCLUDES) $(CPPFLAGS) $(GZIP_CPE_FLAGS) $< -o $@

$(GZIP_DIR)/rapid_firstpass.o: $(GZIP_DIR)/rapid_firstpass.cpp
	$(CXX) $(SLAVE_ARCH_FLAGS) -c $(DEPFLAGS) $(CFLAGS) $(INCLUDES) $(CPPFLAGS) $(GZIP_CPE_FLAGS) -std=c++17 -DNDEBUG -I$(GZIP_DIR)/vendor/rapidgzip $< -o $@

$(GZIP_DIR)/z_%.o: $(GZIP_DIR)/vendor/zlib/%.c
	$(CC) $(SLAVE_ARCH_FLAGS) -c $(DEPFLAGS) $(CFLAGS) $(INCLUDES) $(CPPFLAGS) $(GZIP_CPE_FLAGS) $< -o $@

$(SLAVE_DIR)/%.o: $(SLAVE_DIR)/%.c $(CONFIG_HEADER)
	$(CC) $(SLAVE_ARCH_FLAGS) -c $(DEPFLAGS) $(CFLAGS) $(DFLAGS) $(INCLUDES) $(CPPFLAGS) $< -o $@

$(HOST_DIR)/%.o: $(HOST_DIR)/%.c $(CONFIG_HEADER)
	$(CC) $(HOST_ARCH_FLAGS) -c $(DEPFLAGS) $(CFLAGS) $(DFLAGS) $(INCLUDES) $(CPPFLAGS) $< -o $@

$(HOST_DIR)/%.o: $(HOST_DIR)/%.cpp $(CONFIG_HEADER)
	$(CXX) $(HOST_ARCH_FLAGS) -c $(DEPFLAGS) $(CFLAGS) $(CXXFLAGS) $(DFLAGS) $(INCLUDES) $(CPPFLAGS) $< -o $@

# Link and archive rules
$(PROG): libswbwa.a $(APP_OBJS) $(HOST_DIR)/main.o $(SLAVE_OBJECTS) $(GZIP_OBJECTS)

ifeq ($(USE_MPI),1)
	@set -e; \
	link_cmd="$$( \
		$(CXX) -show $(HYBRID_FLAGS) $(CFLAGS) $(LDFLAGS) \
		$(APP_OBJS) $(HOST_DIR)/main.o $(SLAVE_OBJECTS) $(GZIP_OBJECTS) -o $@ -L. -lswbwa $(LIBS) \
		| sed 's#/single_static#/multi_static#g' \
	)"; \
	case "$$link_cmd" in \
		*"/single_static"*) \
			echo "error: MPI link command still references single_static" >&2; \
			exit 1; \
			;; \
		*"/multi_static"*) \
			;; \
		*) \
			echo "error: MPI wrapper did not expose a multi_static library path" >&2; \
			echo "       check the output of: $(CXX) -show" >&2; \
			exit 1; \
			;; \
	esac; \
	echo "LINK $@ (MPI multi_static)"; \
	echo "$$link_cmd"; \
	eval "$$link_cmd"
else
	$(CXX) $(HYBRID_FLAGS) $(CFLAGS) $(LDFLAGS) $(APP_OBJS) $(HOST_DIR)/main.o $(SLAVE_OBJECTS) $(GZIP_OBJECTS) -o $@ -L. -lswbwa $(LIBS)
endif

libswbwa.a: $(LIB_OBJS)
	$(AR) -csru $@ $(LIB_OBJS)

# Maintenance
clean:
	rm -f gmon.out a.out $(PROG) *.a $(HOST_DIR)/*.o $(HOST_DIR)/*.d \
		$(SLAVE_DIR)/*.o $(SLAVE_DIR)/*.d $(GZIP_DIR)/*.o $(GZIP_DIR)/*.d \
		$(PROG).debug $(PROG).compact

depend:
	@echo "Dependency files are generated automatically during compilation."

-include $(DEPFILES)
