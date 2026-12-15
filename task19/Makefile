CC = gcc
CFLAGS = -Wall -Wextra -Werror -Wfloat-equal -O3
LDFLAGS = -lm

TARGET = a.out
OBJS = main.o io.o solve.o residual.o

all: $(TARGET)

$(TARGET): $(OBJS)
	$(CC) $(OBJS) -o $(TARGET) $(LDFLAGS)

main.o: main.c io.h solve.h residual.h
	$(CC) $(CFLAGS) -c main.c -o main.o

io.o: io.c io.h
	$(CC) $(CFLAGS) -c io.c -o io.o

solve.o: solve.c solve.h
	$(CC) $(CFLAGS) -c solve.c -o solve.o

residual.o: residual.c residual.h
	$(CC) $(CFLAGS) -c residual.c -o residual.o

clean:
	rm -f $(TARGET) $(OBJS)
