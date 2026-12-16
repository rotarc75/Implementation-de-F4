CC = gcc
CFLAGS = -Wall -Wextra -g

TARGET = main
SOURCES = main.c pre_traitement.c ordres.c poly.c F4.c paires.c
OBJECTS = $(SOURCES:.c=.o)
DEPENDENCIES = $(SOURCES:.c=.d)

$(TARGET): $(OBJECTS)
	$(CC) $(CFLAGS) -o $@ $^

%.o: %.c
	$(CC) $(CFLAGS) -c  -MMD -MP $< -o $@


run: $(TARGET)
	./$(TARGET)

.PHONY: clean run

clean:
	rm -f $(OBJECTS) $(DEPENDENCIES) $(TARGET)

-include $(DEPENDENCIES)
