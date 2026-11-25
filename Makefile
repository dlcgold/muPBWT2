# INCLUDE_DIR = include
# SRC_DIR     = lib
# BUILD_DIR   = build
# BIN_DIR     = bin
#
# HTSLIB_DIR    = htslib
# KLIB_DIR      = klib
# SUITESPARSE_DIR = SuiteSparse
#
# SUITESPARSE_LIB = $(SUITESPARSE_DIR)/CSparse/build
#
# # ===== COMPILER =====
# CC = clang
#
# # ===== SOURCES =====
# C_SOURCES = $(wildcard $(SRC_DIR)/*.c)
# C_OBJECTS = $(patsubst $(SRC_DIR)/%.c, $(BUILD_DIR)/%.o, $(C_SOURCES))
#
# MAIN_SOURCE = p-move.c
# MAIN_OBJECT = $(BUILD_DIR)/p-move.o
#
# EXEC = $(BIN_DIR)/p-move
#
# # ===== FLAGS =====
# ifeq ($(DEBUG),1)
#     CFLAGS = -O0 -g -Wextra -DDEBUG  \
#              -I$(INCLUDE_DIR) -I$(KLIB_DIR) -I$(HTSLIB_DIR)
#     $(info *** DEBUG MODE ***)
# else
#     CFLAGS = -O3 -Wextra \
#              -I$(INCLUDE_DIR) -I$(KLIB_DIR) -I$(HTSLIB_DIR)
# endif
#
# # ===== LINKING =====
# LDFLAGS = -L$(HTSLIB_DIR)
# LDLIBS  = -lm -lhts 
#
# # ===== RULES =====
# $(EXEC): $(MAIN_OBJECT) $(C_OBJECTS)
# 	mkdir -p $(BIN_DIR)
# 	$(CC) $^ -o $@ $(LDFLAGS) $(LDLIBS)
#
# $(BUILD_DIR)/p-move.o: p-move.c
# 	mkdir -p $(BUILD_DIR)
# 	$(CC) $(CFLAGS) -c $< -o $@
#
# $(BUILD_DIR)/%.o: $(SRC_DIR)/%.c
# 	mkdir -p $(BUILD_DIR)
# 	$(CC) $(CFLAGS) -c $< -o $@
#
# clean:
# 	rm -rf $(BUILD_DIR) $(BIN_DIR)
#
# .PHONY: clean
#
INCLUDE_DIR = include
SRC_DIR     = lib
BUILD_DIR   = build
BIN_DIR     = bin

HTSLIB_DIR      = htslib
KLIB_DIR        = klib
SUITESPARSE_DIR = SuiteSparse

SUITESPARSE_LIB = $(SUITESPARSE_DIR)/CSparse/build

# ===== COMPILER =====
CC = clang

# ===== SOURCES =====
C_SOURCES = $(wildcard $(SRC_DIR)/*.c)
C_OBJECTS = $(patsubst $(SRC_DIR)/%.c, $(BUILD_DIR)/%.o, $(C_SOURCES))

MAIN_SOURCE = mupbwt2.c
MAIN_OBJECT = $(BUILD_DIR)/mupbwt2.o

EXEC = $(BIN_DIR)/mupbwt2

# ===== FLAGS =====
CFLAGS = -I$(INCLUDE_DIR) -I$(KLIB_DIR) -I$(HTSLIB_DIR) -Wall -Wextra -fopenmp

# ===== MODALITÀ =====
ifeq ($(DEBUG),1)
    CFLAGS += -O0 -g -DDEBUG
    $(info *** DEBUG MODE ***)
else
    OPT_FLAGS = -O3 
    CFLAGS += $(OPT_FLAGS)
    LDFLAGS += $(OPT_FLAGS)
endif

ifeq ($(ASAN),1)
    CFLAGS += -g -fsanitize=address -fno-omit-frame-pointer
    LDFLAGS += -g -fsanitize=address
    $(info *** ASAN MODE ***)
endif

ifeq ($(PROF),1)
    CFLAGS += -g -pg
    LDFLAGS += -g -pg
    $(info *** PROF MODE ***)
endif

ifeq ($(NATIVE),1)
    CFLAGS += -march=native -mtune=native
    $(info *** NATIVE MODE ***)
endif

# ===== LINKING =====
LDFLAGS += -L$(HTSLIB_DIR) -fopenmp    
LDLIBS  = -lm -lhts -lz

# ===== RULES =====
$(EXEC): $(MAIN_OBJECT) $(C_OBJECTS)
		mkdir -p $(BIN_DIR)
		$(CC) $^ -o $@ $(LDFLAGS) $(LDLIBS)

$(BUILD_DIR)/mupbwt2.o: mupbwt2.c
		mkdir -p $(BUILD_DIR)
		$(CC) $(CFLAGS) -c $< -o $@

$(BUILD_DIR)/%.o: $(SRC_DIR)/%.c
		mkdir -p $(BUILD_DIR)
		$(CC) $(CFLAGS) -c $< -o $@

clean:
		rm -rf $(BUILD_DIR) $(BIN_DIR)

.PHONY: clean
