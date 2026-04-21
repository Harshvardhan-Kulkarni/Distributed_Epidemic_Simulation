MPICC   = mpicc
CC      = gcc
CFLAGS  = -O3 -std=c99
LDFLAGS = -lm

all: gccserial gccdistributed

gccserial: main_serial.c file_reader.c
	$(CC) $(CFLAGS) main_serial.c file_reader.c -o gccserial $(LDFLAGS)

gccdistributed: main_distributed.c file_reader.c
	$(MPICC) $(CFLAGS) main_distributed.c file_reader.c -o gccdistributed $(LDFLAGS)