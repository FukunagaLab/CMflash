.DEFAULT_GOAL := all
.DELETE_ON_ERROR:

CC = cc
CXX = c++
AR = ar

VERSION := $(strip $(shell cat VERSION))
TARGET = bin/cmflash
BUILD_DIR = build
VRNA_ROOT = upstream/viennarna-2.7.2
INFERNAL_ROOT = upstream/infernal-1.1.5
INFERNAL_BUILD = $(BUILD_DIR)/infernal
include $(VRNA_ROOT)/sources.mk

CFLAGS ?= -O2
CXXFLAGS ?= -O2 -Wall -Wextra
TREE_ALIGNER_OPT_FLAGS ?= -O3

# Enable OpenMP only when the C++ compiler can also link its runtime.
ifeq ($(origin OPENMP_FLAGS),undefined)
# GNU Make before 4.3 treats a literal # inside a function call as a comment.
openmp_hash := \#
OPENMP_FLAGS := $(shell printf '%s\n' '$(openmp_hash)include <omp.h>' 'int main() { return omp_get_max_threads(); }' | \
    $(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) -fopenmp -x c++ - -o /dev/null >/dev/null 2>&1 && printf '%s' -fopenmp)
endif

INFERNAL_CONFIG = $(INFERNAL_BUILD)/Makefile
INFERNAL_LIB = $(INFERNAL_BUILD)/libinfernal.a
HMMER_LIB = $(INFERNAL_BUILD)/libhmmer.a
EASEL_LIB = $(INFERNAL_BUILD)/libeasel.a
VRNA_LIB = $(BUILD_DIR)/libviennarna27.a
LIBS = $(INFERNAL_LIB) $(HMMER_LIB) $(EASEL_LIB) $(VRNA_LIB)

APP_OBJ := $(patsubst %.cpp,$(BUILD_DIR)/%.o,$(sort $(wildcard src/*.cpp)))
VRNA_OBJ := $(VRNA_SRC:%.c=$(BUILD_DIR)/%.o)

# Read the SIMD flags detected by Infernal's configure for this compiler.
INFERNAL_SIMD_FLAGS = $(shell awk -F= '/^SIMD_FLAGS[[:space:]]*=/ {print $$2}' $(INFERNAL_CONFIG))
APP_INCLUDES = -Isrc -I$(VRNA_ROOT)/src \
    -I$(INFERNAL_BUILD)/src -I$(INFERNAL_ROOT)/src \
    -I$(INFERNAL_BUILD)/hmmer/src -I$(INFERNAL_ROOT)/hmmer/src \
    -I$(INFERNAL_BUILD)/easel -I$(INFERNAL_ROOT)/easel

INFERNAL_FILES := $(shell find $(INFERNAL_ROOT)/src -type f)
HMMER_FILES := $(shell find $(INFERNAL_ROOT)/hmmer/src -type f)
EASEL_FILES := $(wildcard $(INFERNAL_ROOT)/easel/*.c $(INFERNAL_ROOT)/easel/*.h)
CONFIG_TEMPLATES := $(shell find $(INFERNAL_ROOT) -name '*.in')

# Only these translation units create OpenMP teams.
PARALLEL_OBJ := $(addprefix $(BUILD_DIR)/src/,CMflash_generate.o CMflash_select.o CMflash.o)
$(PARALLEL_OBJ): override CXXFLAGS += $(OPENMP_FLAGS)
$(BUILD_DIR)/src/CMflash_parameters.o: VERSION
$(BUILD_DIR)/src/CMflash_parameters.o: override CPPFLAGS += -DCMFLASH_VERSION='"$(VERSION)"'
$(BUILD_DIR)/src/TreeAligner.o: override CXXFLAGS += $(TREE_ALIGNER_OPT_FLAGS)
$(VRNA_OBJ): $(VRNA_ROOT)/sources.mk

.PHONY: all clean
all: $(TARGET)

$(TARGET): $(APP_OBJ) $(LIBS)
	@mkdir -p "$(@D)"
	$(CXX) $(LDFLAGS) $(OPENMP_FLAGS) -o "$@" $(APP_OBJ) $(LIBS) $(LDLIBS) -lm -pthread

$(INFERNAL_CONFIG): Makefile $(INFERNAL_ROOT)/configure $(CONFIG_TEMPLATES)
	@mkdir -p "$(@D)"
	cd "$(@D)" && CC="$(CC)" AR="$(AR)" CFLAGS="$(CFLAGS)" CPPFLAGS="$(CPPFLAGS)" LDFLAGS="$(LDFLAGS)" \
	    $(SHELL) "../../$(INFERNAL_ROOT)/configure" --disable-mpi --disable-threads --without-gsl

$(INFERNAL_LIB): $(INFERNAL_CONFIG) $(INFERNAL_FILES) $(HMMER_FILES) $(EASEL_FILES)
	+$(MAKE) -C "$(INFERNAL_BUILD)" libinfernal.a

$(HMMER_LIB): $(INFERNAL_CONFIG) $(HMMER_FILES) $(EASEL_FILES)
	+$(MAKE) -C "$(INFERNAL_BUILD)" libhmmer.a

$(EASEL_LIB): $(INFERNAL_CONFIG) $(EASEL_FILES)
	+$(MAKE) -C "$(INFERNAL_BUILD)" libeasel.a

$(VRNA_LIB): $(VRNA_OBJ)
	@mkdir -p "$(@D)"
	$(AR) rcs "$@" $^

$(BUILD_DIR)/src/%.o: src/%.cpp Makefile $(INFERNAL_CONFIG)
	@mkdir -p "$(@D)"
	$(CXX) $(CPPFLAGS) $(APP_INCLUDES) $(CXXFLAGS) -std=c++11 -pthread \
	    $(INFERNAL_SIMD_FLAGS) -MMD -MP -c "$<" -o "$@"

# ViennaRNA has its own config.h and include paths.
$(BUILD_DIR)/%.o: %.c Makefile
	@mkdir -p "$(@D)"
	$(CC) $(CPPFLAGS) -I$(VRNA_ROOT) -I$(VRNA_ROOT)/src -DHAVE_CONFIG_H -DVRNA_LOG_NO_DEBUG_RNALIB \
	    $(CFLAGS) -std=gnu11 -fcommon -fno-strict-aliasing -pthread -MMD -MP -c "$<" -o "$@"

clean:
	rm -rf "$(BUILD_DIR)"
	rm -f "$(TARGET)"

-include $(APP_OBJ:.o=.d) $(VRNA_OBJ:.o=.d)
