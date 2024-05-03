CC :=g++
ELF :=main
srcs =$(wildcard *.cpp)
CFLAGS :=  $(CF)
CFLAGS += 

all:$(ELF)
#targets =$(patsubst %.cpp,%.o,$(srcs))
targets =$(srcs)

$(ELF):$(targets)
	$(CC) $(CFLAGS)  $^ -o $@
.PHONY: clean rebuild 
rebuild:clean all
clean:
	rm *.o  *.exe