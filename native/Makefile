CC ?= cc
CFLAGS = -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread
LDFLAGS = -lm -pthread
HEADERS = rw_types.h rw_cad.h rw_sim.h rw_export.h rw_sync.h rw_cae_tet10.h rw_render.h rw_production.h

all: rattleworks rattleworks-mcp

rattleworks: rattleworks.c $(HEADERS)
	$(CC) $(CFLAGS) rattleworks.c -o rattleworks $(LDFLAGS)

rattleworks-mcp: rattleworks_mcp.c $(HEADERS)
	$(CC) $(CFLAGS) rattleworks_mcp.c -o rattleworks-mcp $(LDFLAGS)

clean:
	rm -f rattleworks rattleworks-mcp
