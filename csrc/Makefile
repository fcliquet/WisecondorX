# Build wcx-count, the C read counter used by `wisecondorx convert` when it is
# on PATH. Needs htslib (headers and library) under $(HTSLIB):
#   make HTSLIB=/opt/homebrew           # macOS, Homebrew htslib
#   make HTSLIB=$CONDA_PREFIX           # conda/bioconda htslib
#   make install PREFIX=$CONDA_PREFIX   # copies it to $(PREFIX)/bin

HTSLIB ?= /usr/local
PREFIX ?= /usr/local
CC ?= cc
CFLAGS ?= -O2 -Wall -Wextra

wcx-count: wcx_count.c
	$(CC) $(CFLAGS) -I$(HTSLIB)/include -o $@ $< \
		-L$(HTSLIB)/lib -Wl,-rpath,$(HTSLIB)/lib -lhts

install: wcx-count
	install -d $(PREFIX)/bin
	install -m 755 wcx-count $(PREFIX)/bin/wcx-count

clean:
	rm -f wcx-count

.PHONY: install clean
