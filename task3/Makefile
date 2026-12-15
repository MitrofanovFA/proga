CC = gcc
CFLAGS = -Wall -Wextra -Werror -O3 -pthread
LDFLAGS = -lm -pthread

TARGET = a.out
OBJS = main.o io.o solve.o residual.o synchronize.o get_time.o

all: $(TARGET)

$(TARGET): $(OBJS)
	$(CC) $(OBJS) -o $(TARGET) $(LDFLAGS)

main.o: main.c funcs.h get_time.h synchronize.h
	$(CC) $(CFLAGS) -c main.c -o main.o

io.o: io.c funcs.h synchronize.h
	$(CC) $(CFLAGS) -c io.c -o io.o

solve.o: solve.c funcs.h synchronize.h
	$(CC) $(CFLAGS) -c solve.c -o solve.o

residual.o: residual.c funcs.h synchronize.h
	$(CC) $(CFLAGS) -c residual.c -o residual.o

synchronize.o: synchronize.c synchronize.h
	$(CC) $(CFLAGS) -c synchronize.c -o synchronize.o

get_time.o: get_time.c get_time.h
	$(CC) $(CFLAGS) -c get_time.c -o get_time.o

clean:
	rm -f $(TARGET) $(OBJS)
