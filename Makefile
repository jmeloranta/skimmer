CC = gcc
CFLAGS = -O3 -march=native -fno-math-errno -Wno-stringop-overflow -Wall -Wextra -std=c11 -MMD -MP $(GTK_CFLAGS)
GTK_CFLAGS = $(shell pkg-config --cflags gtk4)
GTK_LIBS = $(shell pkg-config --libs gtk4)
LDFLAGS = -lm -lpthread -ldl

OBJS = main.o fft.o dsp.o tracker.o correlator.o morse.o morse_table.o morse_emit.o speed_lock.o viterbi.o viterbi_score.o calldb.o spots.o audio.o ui.o ui_toolbar.o ui_export.o ui_channels.o ui_spectrum.o ui_markup.o viterbi_helper.o
DEPS = $(OBJS:.o=.d)
TARGET = skimmer
TESTS = gen_test1 gen_test2 gen_test3 gen_test4 gen_test5 gen_test6

all: $(TARGET) $(TESTS)

$(TARGET): $(OBJS)
	$(CC) $(CFLAGS) -o $(TARGET) $(OBJS) $(LDFLAGS) $(GTK_LIBS)

gen_test%: gen_test%.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

%.o: %.c
	$(CC) $(CFLAGS) $(GTK_CFLAGS) -c $< -o $@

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
	rm -f $(OBJS) $(DEPS) $(TARGET) $(TESTS) *.wav *~ *.d

.PHONY: all tests clean
