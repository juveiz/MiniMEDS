# ==========================================
# General Makefile (multi-source, switchable scan)
#
# Switch:
#   SCAN=fd      -> forward-difference root scan (adds -DUSE_FORWARD_DIFF_SCAN)
#   SCAN=horner  -> Horner root scan (default)
#
# ==========================================

LEVEL ?= 1

CC      ?= gcc
#CFLAGS  ?= -g -fno-omit-frame-pointer -march=native
CFLAGS  ?= -O3 -march=native -fno-plt -funroll-loops -flto
#CFLAGS  ?= -O3 -march=native -flto -fno-omit-frame-pointer -fasynchronous-unwind-tables -g
#CFLAGS  ?= -O3 -march=native -funroll-loops -Wall -Wextra -Wshadow -Wconversion
#CFLAGS  ?= -pg -g -O2 -march=native -Wall -Wextra -Wshadow -Wconversion
LDFLAGS ?= -lssl -lcrypto

CFLAGS += -DLEVEL=$(LEVEL)

BIN     ?= time_mini

# Add sources here as your project grows:
SRCS ?= rng.c fips202.c util.c matrixmod.c corankone.c kernel.c contract.c algo3.c key_gen.c sign.c verify.c $(BIN).c

# ------------------------------------------
# Scan selection
# ------------------------------------------
SCAN ?= fd

ifeq ($(SCAN),fd)
  SCAN_CFLAGS := -DUSE_FORWARD_DIFF_SCAN
  SCAN_NAME   := forward-diff
else ifeq ($(SCAN),horner)
  SCAN_CFLAGS := -DUSE_HORNER_SCAN
  SCAN_NAME   := horner
else
  $(error Invalid SCAN value '$(SCAN)'. Use SCAN=fd or SCAN=horner)
endif

# ------------------------------------------
# Derived lists
# ------------------------------------------
OBJS := $(SRCS:.c=.o)
DEPS := $(OBJS:.o=.d)

# ------------------------------------------
# Targets
# ------------------------------------------
.PHONY: all run clean info

one: $(BIN) info

all:
	make BIN=test_algo3 SCAN=$(SCAN)
	make BIN=test_corankone SCAN=$(SCAN)
	make BIN=test_mini SCAN=$(SCAN)
	make BIN=time_mini SCAN=$(SCAN)

info:
	@echo "Building $(BIN) with scan = $(SCAN_NAME)"
	@echo "Sources: $(SRCS)"

$(BIN): $(OBJS)
	$(CC) $(CFLAGS) $(SCAN_CFLAGS) -o $@ $^ $(LDFLAGS)

# Pattern rule: compile any .c into .o and auto-generate .d dependency file
%.o: %.c
	$(CC) $(CFLAGS) $(SCAN_CFLAGS) -MMD -MP -c -o $@ $<

run: all
	@echo "======================================"
	@echo "Running $(BIN) (scan = $(SCAN_NAME))"
	@echo "======================================"
	./$(BIN)

clean:
	rm -f test_algo3 test_corankone test_mini time_mini cross_test bench_keygen bench_sign bench_verify *.o *.d $(OBJS) $(DEPS)

# Include generated dependency files if they exist
-include $(DEPS)

