CC = gcc
CFLAGS = -std=c11 -O3 -Wall -Wextra -Wpedantic -Werror
ifeq ($(OS),Windows_NT)
EXE = .exe
STATIC = -static
endif
SOURCES = src/ldpc_sim.c src/ldpc/common.c src/ldpc/matrix.c src/ldpc/encoder.c src/ldpc/decoder.c src/ldpc_fast/decoder_fast.c src/ldpc_float/decoder_float.c

.PHONY: all portable
all: build/ldpc_sim$(EXE)
build/ldpc_sim$(EXE): $(SOURCES) $(wildcard src/ldpc/*.h src/ldpc_fast/*.h src/ldpc_float/*.h)
	$(CC) $(CFLAGS) $(SOURCES) $(STATIC) -lm -o $@
portable:
	$(CC) $(CFLAGS) -DLDPC_DISABLE_SIMD $(SOURCES) $(STATIC) -lm -o build/ldpc_sim_portable$(EXE)
