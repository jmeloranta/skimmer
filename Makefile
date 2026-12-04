CC = gcc
CFLAGS = -Wall -Wextra -O2 -std=c11 -MMD -MP
LDFLAGS = -lm -lpthread -ldl

OBJS = main.o fft.o dsp.o tracker.o correlator.o morse.o morse_table.o speed_lock.o viterbi.o viterbi_score.o calldb.o spots.o audio.o ui.o
DEPS = $(OBJS:.o=.d)
TARGET = skimmer
TESTS = gen_test1 gen_test2 gen_test3 gen_test4 gen_test5 gen_test6

all: $(TARGET) $(TESTS)

$(TARGET): $(OBJS)
	$(CC) $(CFLAGS) -o $(TARGET) $(OBJS) $(LDFLAGS)

# Pattern rule to build each gen_testX binary from gen_testX.c
gen_test%: gen_test%.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

-include $(DEPS)

tests: $(TARGET) $(TESTS)
	./gen_test1
	./$(TARGET) -q test_track1.wav
	./gen_test2
	./$(TARGET) -q test_track2.wav
	./gen_test3
	./$(TARGET) -q test_track3.wav
	./gen_test4
	./$(TARGET) -q test_track4.wav
	./gen_test5
	./$(TARGET) -q test_track5.wav
	./gen_test6
	./$(TARGET) -q test_track6.wav

clean:
	rm -f $(OBJS) $(DEPS) $(TARGET) $(TESTS) *.wav *~

.PHONY: all tests clean
