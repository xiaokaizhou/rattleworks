CC ?= cc
CFLAGS = -std=c11 -O3 -Wall -Wextra -Wpedantic
LDFLAGS = -lm

all: rattleworks rattleworks-mcp

rattleworks: rattleworks.c rw_types.h rw_cad.h rw_sim.h rw_export.h rw_sync.h
	$(CC) $(CFLAGS) rattleworks.c -o rattleworks $(LDFLAGS)

rattleworks-mcp: rattleworks_mcp.c rw_types.h rw_cad.h rw_sim.h rw_export.h rw_sync.h
	$(CC) $(CFLAGS) rattleworks_mcp.c -o rattleworks-mcp $(LDFLAGS)

clean:
	rm -f rattleworks rattleworks-mcp
