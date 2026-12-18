ifeq ($(shell uname -s),Darwin)
	CC 	 = gcc-16
else
	CC   = gcc
endif
WARN     = -Wall -Wextra -Wshadow -Wpedantic -Wformat=2 -Wstrict-prototypes \
           -Wconversion -Wno-sign-conversion -Werror=return-type
CPPFLAGS = -Isrc -MMD -MP -D_DEFAULT_SOURCE
CFLAGS   = -std=c99 -O3 $(WARN) -fcx-limited-range
LDLIBS   = -lm

BUILD = build
PROG  = hmc
SRCS  = main.c $(wildcard src/*.c)
OBJS  = $(addprefix $(BUILD)/, $(notdir $(SRCS:.c=.o)))

vpath %.c src

all: $(PROG)

$(PROG): $(OBJS)
	$(CC) $(CFLAGS) $^ -o $@ $(LDLIBS)

$(BUILD)/%.o: %.c | $(BUILD)
	$(CC) $(CPPFLAGS) $(CFLAGS) -c $< -o $@

$(BUILD):
	mkdir -p $@

debug: CFLAGS += -O0 -g -fsanitize=address
debug: clean $(PROG)

clean:
	rm -rf $(BUILD) $(PROG)

-include $(OBJS:.o=.d)

.PHONY: all clean debug
