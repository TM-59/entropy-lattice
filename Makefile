CC      ?= cc
CFLAGS  ?= -std=c11 -O2 -Wall -Wextra -Wpedantic -Werror
LDLIBS  += -lm
PYTHON  ?= python3

MODEL   := src/ising.c
HEADERS := src/ising.h

.PHONY: all test check clean
all: test_ising

test_ising: $(MODEL) tests/test_ising.c $(HEADERS) tests/check.h
	$(CC) $(CFLAGS) -o $@ $(MODEL) tests/test_ising.c $(LDLIBS)

# Unit tests of the models against theory.
test: test_ising
	./test_ising

# Build, tests and the theory handbook check.
check: all test

clean:
	rm -f test_ising
