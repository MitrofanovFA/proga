CC = gcc
CFLAGS = -Wall -Wextra -Werror -O3
LDFLAGS = -lm

TARGET = a.out
OBJS = main.o io.o solve.o residual.o

all: $(TARGET)

$(TARGET): $(OBJS)
	$(CC) $(OBJS) -o $(TARGET) $(LDFLAGS)

main.o: main.c funcs.h
	$(CC) $(CFLAGS) -c main.c -o main.o

io.o: io.c funcs.h
	$(CC) $(CFLAGS) -c io.c -o io.o

solve.o: solve.c funcs.h
	$(CC) $(CFLAGS) -c solve.c -o solve.o

residual.o: residual.c funcs.h
	$(CC) $(CFLAGS) -c residual.c -o residual.o

clean:
	rm -f $(TARGET) $(OBJS)
