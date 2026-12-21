.DELETE_ON_ERROR:

CC ?= cc
CFLAGS = -std=c11 -O3 -Wall -Wextra -Wpedantic -Werror -pthread
LDFLAGS = -lm -pthread
HEADERS = rw_types.h rw_cad.h rw_sim.h rw_export.h rw_sync.h rw_cae_tet10.h rw_render.h rw_production.h rw_compile_gate.h

.PHONY: all clean check-gate

all: .cae_compile_gate.stamp rattleworks rattleworks-mcp rwc

rattleworks: rattleworks.c $(HEADERS) .cae_compile_gate.stamp
	$(CC) $(CFLAGS) rattleworks.c -o rattleworks $(LDFLAGS)

rattleworks-mcp: rattleworks_mcp.c $(HEADERS) .cae_compile_gate.stamp
	$(CC) $(CFLAGS) rattleworks_mcp.c -o rattleworks-mcp $(LDFLAGS)

rwc: rwc.c $(HEADERS) .cae_compile_gate.stamp
	$(CC) $(CFLAGS) rwc.c -o rwc $(LDFLAGS)

.cae_compile_gate.stamp: rattleworks_compile_gate.c $(HEADERS) ../examples/juniper_compile_verified.rt
	$(CC) $(CFLAGS) rattleworks_compile_gate.c -o .rw_compile_gate_runner $(LDFLAGS)
	./.rw_compile_gate_runner ../examples/juniper_compile_verified.rt ../examples/output/compile_verified
	@touch .cae_compile_gate.stamp

check-gate:
	rm -f .cae_compile_gate.stamp
	$(MAKE) .cae_compile_gate.stamp

clean:
	rm -f rattleworks rattleworks-mcp rwc .rw_compile_gate_runner .cae_compile_gate.stamp
