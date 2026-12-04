CC      := gcc
CFLAGS  := -Wall -Wextra -O2 -std=c11
LDFLAGS := -lm -lpthread -ldl

TARGET  := skimmer
SRCS    := main.c audio.c ui.c fft.c tracker.c dsp.c morse_table.c viterbi.c speed_lock.c morse.c spotter.c
OBJS    := $(SRCS:.c=.o)
HDRS    := skimmer.h audio.h ui.h dsp.h morse.h morse_internal.h spotter.h miniaudio.h

TEST_GENS := gen_test1 gen_test2 gen_test3 gen_test4 gen_test5 gen_test6
TEST_WAVS := test_track1.wav test_track2.wav test_track3.wav test_track4.wav test_track5.wav test_track6.wav

.PHONY: all generators test clean

all: $(TARGET) generators

$(TARGET): $(OBJS)
	$(CC) $(CFLAGS) -o $@ $(OBJS) $(LDFLAGS)

%.o: %.c $(HDRS)
	$(CC) $(CFLAGS) -c $< -o $@

generators: $(TEST_GENS)

gen_test%: gen_test%.c
	$(CC) $(CFLAGS) $< -lm -o $@

test_track%.wav: gen_test%
	./$<

test: $(TARGET) $(TEST_WAVS)
	@for w in $(TEST_WAVS); do \
		echo "=== Running $$w (headless) ==="; \
		./$(TARGET) -q $$w; \
	done
	@echo ""
	@echo "=== Recent morse_log.txt output ==="
	@tail -n 35 morse_log.txt

clean:
	rm -f $(OBJS) $(TARGET) $(TEST_GENS) $(TEST_WAVS)
